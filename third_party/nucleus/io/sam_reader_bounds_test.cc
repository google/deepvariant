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

#include <cstdint>
#include <cstdio>
#include <string>

#include <gmock/gmock.h>
#include <gmock/gmock-matchers.h>
#include <gmock/gmock-more-matchers.h>

#include "tensorflow/core/platform/test.h"
#include "absl/status/status.h"
#include "htslib/sam.h"
#include "third_party/nucleus/core/status.h"
#include "third_party/nucleus/core/status_matchers.h"
#include "third_party/nucleus/core/statusor.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/io/sam_reader.h"
#include "third_party/nucleus/protos/reads.pb.h"
#include "third_party/nucleus/testing/test_utils.h"
#include "third_party/nucleus/util/utils.h"

namespace nucleus {
namespace {

using ::nucleus::genomics::v1::SamReaderOptions;
using ::nucleus::sam_reader_internal::ConvertToPb;
using ::nucleus::sam_reader_internal::ValidateRecordContigIds;
using ::testing::HasSubstr;

bam_hdr_t* MakeTwoContigHeader() {
  bam_hdr_t* h = sam_hdr_init();
  if (h == nullptr) return nullptr;
  if (sam_hdr_add_line(h, "SQ", "SN", "chr1", "LN", "1000", nullptr) != 0 ||
      sam_hdr_add_line(h, "SQ", "SN", "chr2", "LN", "2000", nullptr) != 0) {
    sam_hdr_destroy(h);
    return nullptr;
  }
  return h;
}

bam1_t* MakePairedRecord(int32_t tid, int32_t mtid, uint16_t extra_flags = 0) {
  bam1_t* b = bam_init1();
  if (b == nullptr) return nullptr;
  uint32_t cigar = (4u << BAM_CIGAR_SHIFT) | BAM_CMATCH;
  if (bam_set1(b, 1, "r", BAM_FPAIRED | extra_flags, /*tid=*/0, /*pos=*/100,
               /*mapq=*/60, /*n_cigar=*/1, &cigar, /*mtid=*/0, /*mpos=*/200,
               /*isize=*/0, /*l_seq=*/4, "ACGT", "IIII", /*l_aux=*/0) < 0) {
    bam_destroy1(b);
    return nullptr;
  }
  b->core.tid = tid;
  b->core.mtid = mtid;
  return b;
}

TEST(SamReaderBoundsTest, ValidateRecordContigIdsRejectsNullPointers) {
  bam_hdr_t* h = MakeTwoContigHeader();
  ASSERT_NE(h, nullptr);
  bam1_t* b = MakePairedRecord(/*tid=*/0, /*mtid=*/0);
  ASSERT_NE(b, nullptr);

  Status null_hdr = ValidateRecordContigIds(nullptr, b);
  EXPECT_EQ(null_hdr.code(), absl::StatusCode::kInvalidArgument);

  Status null_rec = ValidateRecordContigIds(h, nullptr);
  EXPECT_EQ(null_rec.code(), absl::StatusCode::kInvalidArgument);

  bam_destroy1(b);
  sam_hdr_destroy(h);
}

TEST(SamReaderBoundsTest, ValidPairedAndUnmappedReadsSucceed) {
  bam_hdr_t* h = MakeTwoContigHeader();
  ASSERT_NE(h, nullptr);

  // Mapped read with mapped mate on second contig.
  bam1_t* mapped = MakePairedRecord(/*tid=*/0, /*mtid=*/1);
  ASSERT_NE(mapped, nullptr);
  ReadStruct read_struct;
  EXPECT_THAT(ConvertToPb(h, mapped, SamReaderOptions(), &read_struct), IsOK());
  EXPECT_TRUE(read_struct.has_alignment);
  EXPECT_EQ(read_struct.alignment.position.reference_name, "chr1");
  EXPECT_TRUE(read_struct.has_next_mate_position);
  EXPECT_EQ(read_struct.next_mate_position.reference_name, "chr2");
  bam_destroy1(mapped);

  // Paired read with unavailable mate contig ('*' -> mtid == -1) is treated as
  // unmapped mate without error.
  bam1_t* star_mate = MakePairedRecord(/*tid=*/0, /*mtid=*/-1);
  ASSERT_NE(star_mate, nullptr);
  EXPECT_THAT(ConvertToPb(h, star_mate, SamReaderOptions(), &read_struct),
              IsOK());
  EXPECT_TRUE(read_struct.has_alignment);
  EXPECT_FALSE(read_struct.has_next_mate_position);
  bam_destroy1(star_mate);

  sam_hdr_destroy(h);

  // Unaligned header (n_targets == 0) with unmapped tid/mtid (-1) succeeds.
  bam_hdr_t* empty_hdr = sam_hdr_init();
  ASSERT_NE(empty_hdr, nullptr);
  ASSERT_EQ(empty_hdr->n_targets, 0);
  bam1_t* unmapped = MakePairedRecord(
      /*tid=*/-1, /*mtid=*/-1, /*extra_flags=*/BAM_FUNMAP | BAM_FMUNMAP);
  ASSERT_NE(unmapped, nullptr);
  EXPECT_THAT(
      ConvertToPb(empty_hdr, unmapped, SamReaderOptions(), &read_struct),
      IsOK());
  EXPECT_FALSE(read_struct.has_alignment);
  EXPECT_FALSE(read_struct.has_next_mate_position);
  bam_destroy1(unmapped);
  sam_hdr_destroy(empty_hdr);
}

TEST(SamReaderBoundsTest, ConvertToPbRejectsOutOfBoundsMateTid) {
  bam_hdr_t* h = MakeTwoContigHeader();
  ASSERT_NE(h, nullptr);
  ASSERT_EQ(h->n_targets, 2);

  for (int32_t bad_mtid : {-2, 2, 4096}) {
    bam1_t* b = MakePairedRecord(/*tid=*/0, /*mtid=*/bad_mtid);
    ASSERT_NE(b, nullptr);
    ReadStruct read_struct;
    Status status = ConvertToPb(h, b, SamReaderOptions(), &read_struct);
    EXPECT_EQ(status.code(), absl::StatusCode::kDataLoss)
        << "mtid=" << bad_mtid;
    EXPECT_THAT(status.error_message(), HasSubstr("mtid"));
    bam_destroy1(b);
  }

  // Corrupt mtid is rejected even if the read would otherwise be filtered out
  // by ReadRequirements (e.g. duplicate read).
  bam1_t* dup = MakePairedRecord(/*tid=*/0, /*mtid=*/4096, BAM_FDUP);
  ASSERT_NE(dup, nullptr);
  SamReaderOptions req_opts;
  req_opts.mutable_read_requirements()->set_keep_duplicates(false);
  ReadStruct read_struct;
  Status dup_status = ConvertToPb(h, dup, req_opts, &read_struct);
  EXPECT_EQ(dup_status.code(), absl::StatusCode::kDataLoss);
  bam_destroy1(dup);

  sam_hdr_destroy(h);
}

TEST(SamReaderBoundsTest, ConvertToPbRejectsOutOfBoundsTid) {
  bam_hdr_t* h = MakeTwoContigHeader();
  ASSERT_NE(h, nullptr);
  ASSERT_EQ(h->n_targets, 2);

  for (int32_t bad_tid : {-2, 2, 4096}) {
    bam1_t* b = MakePairedRecord(/*tid=*/bad_tid, /*mtid=*/0);
    ASSERT_NE(b, nullptr);
    ReadStruct read_struct;
    Status status = ConvertToPb(h, b, SamReaderOptions(), &read_struct);
    EXPECT_EQ(status.code(), absl::StatusCode::kDataLoss) << "tid=" << bad_tid;
    EXPECT_THAT(status.error_message(), HasSubstr("tid"));
    bam_destroy1(b);
  }

  sam_hdr_destroy(h);

  // Header with 0 contigs rejects tid == 0 before dereferencing target_name.
  bam_hdr_t* empty_hdr = sam_hdr_init();
  ASSERT_NE(empty_hdr, nullptr);
  bam1_t* b = MakePairedRecord(/*tid=*/0, /*mtid=*/-1);
  ASSERT_NE(b, nullptr);
  ReadStruct read_struct;
  Status status = ConvertToPb(empty_hdr, b, SamReaderOptions(), &read_struct);
  EXPECT_EQ(status.code(), absl::StatusCode::kDataLoss);
  bam_destroy1(b);
  sam_hdr_destroy(empty_hdr);
}

TEST(SamReaderBoundsTest, QueryAndIterateRejectOutOfBoundsMateTid) {
  for (int32_t bad_mtid : {-2, 1, 4096}) {
    const std::string path = MakeTempFile("oob_mtid.bam");
    const std::string idx_path = path + ".bai";
    samFile* out = sam_open(path.c_str(), "wb");
    ASSERT_NE(out, nullptr);
    sam_hdr_t* wh = sam_hdr_init();
    ASSERT_NE(wh, nullptr);
    ASSERT_EQ(sam_hdr_add_line(wh, "SQ", "SN", "chr1", "LN", "1000", nullptr),
              0);
    ASSERT_EQ(sam_hdr_write(out, wh), 0);
    ASSERT_EQ(sam_idx_init(out, wh, 0, idx_path.c_str()), 0);

    bam1_t* b = MakePairedRecord(/*tid=*/0, /*mtid=*/bad_mtid);
    ASSERT_NE(b, nullptr);
    ASSERT_GE(sam_write1(out, wh, b), 0);
    ASSERT_EQ(sam_idx_save(out), 0);
    bam_destroy1(b);
    sam_hdr_destroy(wh);
    ASSERT_EQ(sam_close(out), 0);

    // Query without downsampling.
    {
      auto reader_or = SamReader::FromFile(path, SamReaderOptions());
      ASSERT_THAT(reader_or, IsOK());
      auto it_or = reader_or.ValueOrDie()->Query(MakeRange("chr1", 90, 200));
      ASSERT_THAT(it_or, IsOK());
      ReadStruct read_struct;
      StatusOr<bool> next_or = it_or.ValueOrDie()->Next(&read_struct);
      EXPECT_EQ(next_or.status().code(), absl::StatusCode::kDataLoss)
          << "Query mtid=" << bad_mtid;
    }

    // Query with aggressive downsampling (verifying SamQueryIterable rejects
    // corrupt records before KeepDownsampled skips ConvertToPb).
    {
      SamReaderOptions ds_opts;
      ds_opts.set_downsample_fraction(0.0001);
      ds_opts.set_random_seed(12345);
      auto reader_or = SamReader::FromFile(path, ds_opts);
      ASSERT_THAT(reader_or, IsOK());
      auto it_or = reader_or.ValueOrDie()->Query(MakeRange("chr1", 90, 200));
      ASSERT_THAT(it_or, IsOK());
      ReadStruct read_struct;
      StatusOr<bool> next_or = it_or.ValueOrDie()->Next(&read_struct);
      EXPECT_EQ(next_or.status().code(), absl::StatusCode::kDataLoss)
          << "Downsampled Query mtid=" << bad_mtid;
    }

    // Iterate path.
    {
      auto reader_or = SamReader::FromFile(path, SamReaderOptions());
      ASSERT_THAT(reader_or, IsOK());
      auto it_or = reader_or.ValueOrDie()->Iterate();
      ASSERT_THAT(it_or, IsOK());
      ReadStruct read_struct;
      StatusOr<bool> next_or = it_or.ValueOrDie()->Next(&read_struct);
      EXPECT_EQ(next_or.status().code(), absl::StatusCode::kDataLoss)
          << "Iterate mtid=" << bad_mtid;
    }

    std::remove(path.c_str());
    std::remove(idx_path.c_str());
  }
}

}  // namespace
}  // namespace nucleus
