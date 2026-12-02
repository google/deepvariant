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

#include "third_party/nucleus/io/vcf_conversion.h"

#include <cstdint>

#include <gmock/gmock.h>
#include <gmock/gmock-matchers.h>
#include <gmock/gmock-more-matchers.h>

#include "tensorflow/core/platform/test.h"
#include "absl/status/status.h"
#include "htslib/vcf.h"
#include "third_party/nucleus/core/status_matchers.h"
#include "third_party/nucleus/protos/variants.pb.h"

namespace nucleus {
namespace {

TEST(VcfRecordConverterTest, MatchingSampleCountSucceeds) {
  bcf_hdr_t* h = bcf_hdr_init("w");
  ASSERT_NE(h, nullptr);
  ASSERT_EQ(bcf_hdr_append(h, "##fileformat=VCFv4.2"), 0);
  ASSERT_EQ(bcf_hdr_append(h, "##contig=<ID=chr1,length=1000>"), 0);
  ASSERT_EQ(
      bcf_hdr_append(
          h, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">"),
      0);
  ASSERT_EQ(
      bcf_hdr_append(
          h, "##FORMAT=<ID=PS,Number=1,Type=String,Description=\"PS\">"),
      0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S1"), 0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S2"), 0);
  ASSERT_EQ(bcf_hdr_sync(h), 0);
  ASSERT_EQ(bcf_hdr_nsamples(h), 2);

  bcf1_t* v = bcf_init();
  ASSERT_NE(v, nullptr);
  v->rid = 0;
  v->pos = 100;
  v->rlen = 1;
  ASSERT_EQ(bcf_update_alleles_str(h, v, "A,C"), 0);
  int32_t gts[4] = {bcf_gt_unphased(0), bcf_gt_unphased(1), bcf_gt_unphased(0),
                    bcf_gt_unphased(0)};
  ASSERT_EQ(bcf_update_genotypes(h, v, gts, 4), 0);
  const char* ps[2] = {"X", "Y"};
  ASSERT_EQ(bcf_update_format_string(h, v, "PS", ps, 2), 0);

  genomics::v1::VcfHeader hdr_pb;
  VcfHeaderConverter::ConvertToPb(h, &hdr_pb);
  VcfRecordConverter conv(hdr_pb, /*infos_to_exclude=*/{},
                          /*formats_to_exclude=*/{},
                          /*gl_and_pl_in_info_map=*/false);
  genomics::v1::Variant variant;
  EXPECT_THAT(conv.ConvertToPb(h, v, &variant), IsOK());
  ASSERT_EQ(variant.calls_size(), 2);
  EXPECT_EQ(variant.calls(0).call_set_name(), "S1");
  EXPECT_EQ(variant.calls(1).call_set_name(), "S2");

  bcf_destroy(v);
  bcf_hdr_destroy(h);
}

TEST(VcfRecordConverterTest, MatchingZeroSampleCountSucceeds) {
  bcf_hdr_t* h = bcf_hdr_init("w");
  ASSERT_NE(h, nullptr);
  ASSERT_EQ(bcf_hdr_append(h, "##fileformat=VCFv4.2"), 0);
  ASSERT_EQ(bcf_hdr_append(h, "##contig=<ID=chr1,length=1000>"), 0);
  ASSERT_EQ(bcf_hdr_sync(h), 0);
  ASSERT_EQ(bcf_hdr_nsamples(h), 0);

  bcf1_t* v = bcf_init();
  ASSERT_NE(v, nullptr);
  v->rid = 0;
  v->pos = 100;
  v->rlen = 1;
  ASSERT_EQ(bcf_update_alleles_str(h, v, "A,C"), 0);

  genomics::v1::VcfHeader hdr_pb;
  VcfHeaderConverter::ConvertToPb(h, &hdr_pb);
  VcfRecordConverter conv(hdr_pb, /*infos_to_exclude=*/{},
                          /*formats_to_exclude=*/{},
                          /*gl_and_pl_in_info_map=*/false);
  genomics::v1::Variant variant;
  EXPECT_THAT(conv.ConvertToPb(h, v, &variant), IsOK());
  EXPECT_EQ(variant.calls_size(), 0);

  bcf_destroy(v);
  bcf_hdr_destroy(h);
}

TEST(VcfRecordConverterTest, RejectsRecordWithFewerSamplesThanHeader) {
  bcf_hdr_t* h = bcf_hdr_init("w");
  ASSERT_NE(h, nullptr);
  ASSERT_EQ(bcf_hdr_append(h, "##fileformat=VCFv4.2"), 0);
  ASSERT_EQ(bcf_hdr_append(h, "##contig=<ID=chr1,length=1000>"), 0);
  ASSERT_EQ(
      bcf_hdr_append(
          h, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">"),
      0);
  ASSERT_EQ(
      bcf_hdr_append(
          h, "##FORMAT=<ID=PS,Number=1,Type=String,Description=\"PS\">"),
      0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S1"), 0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S2"), 0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S3"), 0);
  ASSERT_EQ(bcf_hdr_sync(h), 0);
  ASSERT_EQ(bcf_hdr_nsamples(h), 3);

  bcf1_t* v = bcf_init();
  ASSERT_NE(v, nullptr);
  v->rid = 0;
  v->pos = 100;
  v->rlen = 1;
  ASSERT_EQ(bcf_update_alleles_str(h, v, "A,C"), 0);
  int32_t gts[6] = {bcf_gt_unphased(0), bcf_gt_unphased(0),
                    bcf_gt_unphased(0), bcf_gt_unphased(0),
                    bcf_gt_unphased(0), bcf_gt_unphased(0)};
  ASSERT_EQ(bcf_update_genotypes(h, v, gts, 6), 0);
  const char* ps[3] = {"X", "Y", "Z"};
  ASSERT_EQ(bcf_update_format_string(h, v, "PS", ps, 3), 0);

  // Simulate a malformed BCF record whose sample count is smaller than the
  // header sample count.
  v->n_sample = 1;

  genomics::v1::VcfHeader hdr_pb;
  VcfHeaderConverter::ConvertToPb(h, &hdr_pb);
  VcfRecordConverter conv(hdr_pb, /*infos_to_exclude=*/{},
                          /*formats_to_exclude=*/{},
                          /*gl_and_pl_in_info_map=*/false);
  genomics::v1::Variant variant;
  Status status = conv.ConvertToPb(h, v, &variant);
  EXPECT_EQ(status.code(), absl::StatusCode::kDataLoss);
  EXPECT_THAT(status.error_message(),
              ::testing::HasSubstr("does not match header"));

  bcf_destroy(v);
  bcf_hdr_destroy(h);
}

TEST(VcfRecordConverterTest, RejectsRecordWithMoreSamplesThanHeader) {
  bcf_hdr_t* h = bcf_hdr_init("w");
  ASSERT_NE(h, nullptr);
  ASSERT_EQ(bcf_hdr_append(h, "##fileformat=VCFv4.2"), 0);
  ASSERT_EQ(bcf_hdr_append(h, "##contig=<ID=chr1,length=1000>"), 0);
  ASSERT_EQ(
      bcf_hdr_append(
          h, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">"),
      0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S1"), 0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S2"), 0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S3"), 0);
  ASSERT_EQ(bcf_hdr_sync(h), 0);
  ASSERT_EQ(bcf_hdr_nsamples(h), 3);

  bcf1_t* v = bcf_init();
  ASSERT_NE(v, nullptr);
  v->rid = 0;
  v->pos = 100;
  v->rlen = 1;
  ASSERT_EQ(bcf_update_alleles_str(h, v, "A,C"), 0);
  int32_t gts[6] = {bcf_gt_unphased(0), bcf_gt_unphased(0),
                    bcf_gt_unphased(0), bcf_gt_unphased(0),
                    bcf_gt_unphased(0), bcf_gt_unphased(0)};
  ASSERT_EQ(bcf_update_genotypes(h, v, gts, 6), 0);

  // Simulate a malformed BCF record whose sample count exceeds the header
  // sample count.
  v->n_sample = 5;

  genomics::v1::VcfHeader hdr_pb;
  VcfHeaderConverter::ConvertToPb(h, &hdr_pb);
  VcfRecordConverter conv(hdr_pb, /*infos_to_exclude=*/{},
                          /*formats_to_exclude=*/{},
                          /*gl_and_pl_in_info_map=*/false);
  genomics::v1::Variant variant;
  Status status = conv.ConvertToPb(h, v, &variant);
  EXPECT_EQ(status.code(), absl::StatusCode::kDataLoss);
  EXPECT_THAT(status.error_message(),
              ::testing::HasSubstr("does not match header"));

  bcf_destroy(v);
  bcf_hdr_destroy(h);
}

TEST(VcfRecordConverterTest, RejectsPackedRecordBeforeUnpacking) {
  bcf_hdr_t* h = bcf_hdr_init("w");
  ASSERT_NE(h, nullptr);
  ASSERT_EQ(bcf_hdr_append(h, "##fileformat=VCFv4.2"), 0);
  ASSERT_EQ(bcf_hdr_append(h, "##contig=<ID=chr1,length=1000>"), 0);
  ASSERT_EQ(
      bcf_hdr_append(
          h, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">"),
      0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S1"), 0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S2"), 0);
  ASSERT_EQ(bcf_hdr_sync(h), 0);

  bcf1_t* v = bcf_init();
  ASSERT_NE(v, nullptr);
  v->rid = 0;
  v->pos = 100;
  v->rlen = 1;
  ASSERT_EQ(bcf_update_alleles_str(h, v, "A,C"), 0);
  int32_t gts[4] = {bcf_gt_unphased(0), bcf_gt_unphased(1), bcf_gt_unphased(0),
                    bcf_gt_unphased(0)};
  ASSERT_EQ(bcf_update_genotypes(h, v, gts, 4), 0);

  bcf1_t* packed = bcf_dup(v);
  ASSERT_NE(packed, nullptr);
  ASSERT_EQ(packed->unpacked, 0);
  packed->n_sample = 1;

  genomics::v1::VcfHeader hdr_pb;
  VcfHeaderConverter::ConvertToPb(h, &hdr_pb);
  VcfRecordConverter conv(hdr_pb, /*infos_to_exclude=*/{},
                          /*formats_to_exclude=*/{},
                          /*gl_and_pl_in_info_map=*/false);
  genomics::v1::Variant variant;
  Status status = conv.ConvertToPb(h, packed, &variant);
  EXPECT_EQ(status.code(), absl::StatusCode::kDataLoss);
  EXPECT_EQ(packed->unpacked, 0);

  bcf_destroy(packed);
  bcf_destroy(v);
  bcf_hdr_destroy(h);
}

TEST(VcfFormatFieldAdapterTest, RejectsSampleCountMismatch) {
  bcf_hdr_t* h = bcf_hdr_init("w");
  ASSERT_NE(h, nullptr);
  ASSERT_EQ(bcf_hdr_append(h, "##fileformat=VCFv4.2"), 0);
  ASSERT_EQ(bcf_hdr_append(h, "##contig=<ID=chr1,length=1000>"), 0);
  ASSERT_EQ(
      bcf_hdr_append(
          h, "##FORMAT=<ID=PS,Number=1,Type=String,Description=\"PS\">"),
      0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S1"), 0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S2"), 0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S3"), 0);
  ASSERT_EQ(bcf_hdr_sync(h), 0);

  bcf1_t* v = bcf_init();
  ASSERT_NE(v, nullptr);
  v->rid = 0;
  v->pos = 100;
  v->rlen = 1;
  ASSERT_EQ(bcf_update_alleles_str(h, v, "A,C"), 0);
  const char* ps[3] = {"X", "Y", "Z"};
  ASSERT_EQ(bcf_update_format_string(h, v, "PS", ps, 3), 0);

  VcfFormatFieldAdapter adapter("PS", BCF_HT_STR);
  genomics::v1::Variant variant;
  variant.add_calls()->set_call_set_name("S1");

  v->n_sample = 1;
  Status fewer_status = adapter.DecodeValues(h, v, &variant);
  EXPECT_EQ(fewer_status.code(), absl::StatusCode::kDataLoss);

  v->n_sample = 5;
  Status more_status = adapter.DecodeValues(h, v, &variant);
  EXPECT_EQ(more_status.code(), absl::StatusCode::kDataLoss);

  bcf_destroy(v);
  bcf_hdr_destroy(h);
}

TEST(VcfFormatFieldAdapterTest, RejectsVariantCallCountMismatch) {
  bcf_hdr_t* h = bcf_hdr_init("w");
  ASSERT_NE(h, nullptr);
  ASSERT_EQ(bcf_hdr_append(h, "##fileformat=VCFv4.2"), 0);
  ASSERT_EQ(bcf_hdr_append(h, "##contig=<ID=chr1,length=1000>"), 0);
  ASSERT_EQ(
      bcf_hdr_append(
          h, "##FORMAT=<ID=PS,Number=1,Type=String,Description=\"PS\">"),
      0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S1"), 0);
  ASSERT_EQ(bcf_hdr_add_sample(h, "S2"), 0);
  ASSERT_EQ(bcf_hdr_sync(h), 0);

  bcf1_t* v = bcf_init();
  ASSERT_NE(v, nullptr);
  v->rid = 0;
  v->pos = 100;
  v->rlen = 1;
  ASSERT_EQ(bcf_update_alleles_str(h, v, "A,C"), 0);
  const char* ps[2] = {"X", "Y"};
  ASSERT_EQ(bcf_update_format_string(h, v, "PS", ps, 2), 0);

  VcfFormatFieldAdapter adapter("PS", BCF_HT_STR);
  genomics::v1::Variant variant;
  variant.add_calls()->set_call_set_name("S1");

  Status status = adapter.DecodeValues(h, v, &variant);
  EXPECT_EQ(status.code(), absl::StatusCode::kFailedPrecondition);

  bcf_destroy(v);
  bcf_hdr_destroy(h);
}

}  // namespace
}  // namespace nucleus
