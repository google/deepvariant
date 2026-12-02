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
 */

#include "deepvariant/gbz_base/gbz_base_reader.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "deepvariant/gbz_base/gbz_base_c_api.h"
#include "absl/log/log.h"
#include "absl/status/status.h"
#include "absl/status/statusor.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/string_view.h"
#include "absl/strings/strip.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/protos/cigar.pb.h"
#include "third_party/nucleus/protos/position.pb.h"
#include "third_party/nucleus/protos/range.pb.h"
#include "third_party/nucleus/protos/reads.pb.h"
#include "third_party/nucleus/util/utils.h"

namespace learning {
namespace genomics {
namespace deepvariant {
namespace {

nucleus::genomics::v1::CigarUnit_Operation ParseProtoCigarOp(char op) {
  switch (op) {
    case 'M':
      return nucleus::genomics::v1::CigarUnit::ALIGNMENT_MATCH;
    case 'I':
      return nucleus::genomics::v1::CigarUnit::INSERT;
    case 'D':
      return nucleus::genomics::v1::CigarUnit::DELETE;
    default:
      return nucleus::genomics::v1::CigarUnit::OPERATION_UNSPECIFIED;
  }
}

nucleus::CigarOpType ParseStructCigarOp(char op) {
  return static_cast<nucleus::CigarOpType>(ParseProtoCigarOp(op));
}

GbzBaseSession* OpenGbzBaseSession(const std::string& db_path) {
  std::string resolved_path = db_path;
  return gbz_base_open(resolved_path.c_str());
}

}  // namespace

GbzBaseReader::GbzBaseReader(const std::string& db_path,
                             absl::string_view sample_name, int context,
                             absl::string_view chrom_prefix)
    : session_(OpenGbzBaseSession(db_path)),
      sample_name_(sample_name),
      context_(context),
      chrom_prefix_(chrom_prefix) {
  if (session_ == nullptr) {
    LOG(ERROR) << "Failed to open GBZ-base database at: " << db_path;
  }
}

GbzBaseReader::GbzBaseReader(GbzBaseSession* session,
                             absl::string_view sample_name, int context,
                             absl::string_view chrom_prefix)
    : session_(session),
      sample_name_(sample_name),
      context_(context),
      chrom_prefix_(chrom_prefix) {}

GbzBaseReader::~GbzBaseReader() {
  Close();
}

void GbzBaseReader::Close() {
  if (session_ != nullptr) {
    gbz_base_close(session_);
    session_ = nullptr;
  }
}

bool GbzBaseReader::IsOpen() const { return session_ != nullptr; }

absl::StatusOr<int64_t> GbzBaseReader::NumHaplotypes() {
  if (session_ == nullptr) {
    return absl::FailedPreconditionError("GBZ-base database is not open.");
  }
  const int64_t count = gbz_base_num_haplotypes(session_, sample_name_.c_str());
  if (count < 0) {
    return absl::UnknownError("Failed to query GBZ-base haplotype count.");
  }
  return count;
}

absl::StatusOr<int64_t> GbzBaseReader::NumSamples() {
  if (session_ == nullptr) {
    return absl::FailedPreconditionError("GBZ-base database is not open.");
  }
  const int64_t count = gbz_base_num_samples(session_, sample_name_.c_str());
  if (count < 0) {
    return absl::UnknownError("Failed to query GBZ-base sample count.");
  }
  return count;
}

absl::StatusOr<std::unique_ptr<GbzBaseReader>> GbzBaseReader::Create(
    const std::string& db_path, absl::string_view sample_name, int context,
    absl::string_view chrom_prefix) {
  GbzBaseSession* session = OpenGbzBaseSession(db_path);
  if (session == nullptr) {
    return absl::UnknownError(
        absl::StrCat("Failed to open GBZ-base database at: ", db_path));
  }
  return std::unique_ptr<GbzBaseReader>(
      new GbzBaseReader(session, sample_name, context, chrom_prefix));
}

absl::StatusOr<GbzBaseReader::PackedQueryResult>
GbzBaseReader::ExecutePackedQuery(const nucleus::genomics::v1::Range& range) {
  if (session_ == nullptr) {
    return absl::UnknownError("GBZ-base database is not open.");
  }

  // StripPrefix is a no-op when chrom_prefix_ is empty or does not match.
  const std::string contig(
      absl::StripPrefix(range.reference_name(), chrom_prefix_));
  PackedQueryResult res(gbz_base_query_packed(session_, sample_name_.c_str(),
                                              contig.c_str(), range.start(),
                                              range.end(), context_));
  if (res == nullptr) {
    return absl::UnknownError("GBZ-base query failed.");
  }
  if (res->error != nullptr) {
    std::string msg = absl::StrCat("GBZ-base query for ",
                                   range.reference_name(),
                                   " failed: ", res->error);
    return res->status == GBZ_BASE_NOT_FOUND ? absl::NotFoundError(msg)
                                             : absl::UnknownError(msg);
  }
  return res;
}

absl::StatusOr<std::vector<nucleus::genomics::v1::Read>>
GbzBaseReader::Query(const nucleus::genomics::v1::Range& range) {
  absl::StatusOr<PackedQueryResult> query_res = ExecutePackedQuery(range);
  if (!query_res.ok()) {
    return query_res.status();
  }
  const PackedQueryResult& res = *query_res;

  const std::string full_chrom = absl::StrCat(
      chrom_prefix_, res->contig_len > 0
                         ? absl::string_view(res->contig, res->contig_len)
                         : absl::string_view());
  std::vector<nucleus::genomics::v1::Read> reads;
  reads.reserve(res->num_reads);
  for (size_t i = 0; i < res->num_reads; ++i) {
    const CGbzHaplotypePacked& hap = res->reads[i];
    nucleus::genomics::v1::Read read;
    read.set_fragment_name(absl::StrCat("haplotype_", hap.haplotype_id));
    if (hap.bases_len > 0) {
      read.set_aligned_sequence(hap.bases, hap.bases_len);
    }
    read.set_number_reads(2);
    read.set_proper_placement(true);
    read.set_aligned_quality(std::string(hap.bases_len, static_cast<char>(30)));

    nucleus::genomics::v1::LinearAlignment& aln = *read.mutable_alignment();
    aln.set_mapping_quality(90);
    *aln.mutable_position() = nucleus::MakePosition(full_chrom, hap.start);
    for (size_t j = 0; j < hap.num_cigar_ops; ++j) {
      const CGbzCigarOp& op = hap.cigar_ops[j];
      nucleus::genomics::v1::CigarUnit& unit = *aln.add_cigar();
      unit.set_operation(ParseProtoCigarOp(static_cast<char>(op.op)));
      unit.set_operation_length(op.len);
    }
    reads.push_back(std::move(read));
  }
  return reads;
}

absl::StatusOr<std::vector<nucleus::genomics::v1::Read>>
GbzBaseReader::Query(const nucleus::RangeStruct& range) {
  return Query(RangeStructToProto(range));
}

absl::StatusOr<std::vector<std::shared_ptr<nucleus::ReadStruct>>>
GbzBaseReader::QueryReadStruct(const nucleus::genomics::v1::Range& range) {
  absl::StatusOr<PackedQueryResult> query_res = ExecutePackedQuery(range);
  if (!query_res.ok()) {
    return query_res.status();
  }
  const PackedQueryResult& res = *query_res;

  const std::string full_chrom = absl::StrCat(
      chrom_prefix_, res->contig_len > 0
                         ? absl::string_view(res->contig, res->contig_len)
                         : absl::string_view());
  std::vector<std::shared_ptr<nucleus::ReadStruct>> reads;
  reads.reserve(res->num_reads);
  for (size_t i = 0; i < res->num_reads; ++i) {
    const CGbzHaplotypePacked& hap = res->reads[i];
    auto read = std::make_shared<nucleus::ReadStruct>();
    read->fragment_name = absl::StrCat("haplotype_", hap.haplotype_id);
    if (hap.bases_len > 0) {
      read->aligned_sequence.assign(hap.bases, hap.bases_len);
    }
    read->number_reads = 2;
    read->proper_placement = true;
    read->aligned_quality.assign(hap.bases_len, static_cast<char>(30));
    read->has_alignment = true;
    read->alignment.position.reference_name = full_chrom;
    read->alignment.position.position = hap.start;
    read->alignment.mapping_quality = 90;

    read->alignment.cigar.reserve(hap.num_cigar_ops);
    for (size_t j = 0; j < hap.num_cigar_ops; ++j) {
      const CGbzCigarOp& op = hap.cigar_ops[j];
      read->alignment.cigar.push_back(
          {ParseStructCigarOp(static_cast<char>(op.op)),
           static_cast<int64_t>(op.len)});
    }
    reads.push_back(std::move(read));
  }
  return reads;
}

absl::StatusOr<std::vector<std::shared_ptr<nucleus::ReadStruct>>>
GbzBaseReader::QueryReadStruct(const nucleus::RangeStruct& range) {
  return QueryReadStruct(RangeStructToProto(range));
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
