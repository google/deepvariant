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

// Checks GbzBaseReader (.gbz.db) against golden haplotype reads captured from
// the deleted legacy nucleus::GbzReader (.gbz). On every window where the
// legacy reader queried the graph directly (rather than reusing reads from its
// legacy single-region cache), GbzBaseReader returns the exact same reads.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "deepvariant/gbz_base/gbz_base_c_api.h"
#include "deepvariant/gbz_base/gbz_base_reader.h"
#include "tensorflow/core/platform/test.h"
#include "absl/container/flat_hash_map.h"
#include "absl/status/statusor.h"
#include "absl/strings/numbers.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/str_split.h"
#include "absl/strings/string_view.h"
#include "absl/strings/strip.h"
#include "third_party/nucleus/core/status.h"
#include "third_party/nucleus/core/statusor.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/io/text_reader.h"
#include "third_party/nucleus/protos/cigar.pb.h"
#include "third_party/nucleus/protos/range.pb.h"
#include "third_party/nucleus/protos/reads.pb.h"
#include "third_party/nucleus/testing/test_utils.h"
#include "third_party/nucleus/util/utils.h"

namespace learning {
namespace genomics {
namespace deepvariant {
namespace {

constexpr absl::string_view kSample = "GRCh38";
// Captured from the legacy reader before it was deleted (see its `#` header).
// Never regenerate it from GbzBaseReader: that would make this test circular.
constexpr absl::string_view kGoldenReadsFile =
    "micb-kir3dl1.legacy_gbz_reader.golden.tsv.gz";

// GRCh38 intervals covered by the micb-kir3dl1 test graph. Each is a path
// fragment starting at `start`.
struct Interval {
  absl::string_view contig;
  int64_t start;
  int64_t end;
};
constexpr Interval kIntervals[] = {
    {"chr6", 31498140, 31511173},
    {"chr19", 54816436, 54830779},
};

constexpr char kCigarOps[] = "?MIDNSHP=X";

// Returns a SAM-style CIGAR string for `read`.
//
// Args:
//   read: Haplotype read struct whose CIGAR operations are formatted.
std::string CigarString(const nucleus::ReadStruct& read) {
  std::string s;
  for (const auto& unit : read.alignment.cigar) {
    absl::StrAppend(
        &s, unit.operation_length,
        std::string(1, kCigarOps[static_cast<int>(unit.operation)]));
  }
  return s;
}

// Returns a SAM-style CIGAR string for `read`.
//
// Args:
//   read: Haplotype read proto whose CIGAR operations are formatted.
std::string CigarString(const nucleus::genomics::v1::Read& read) {
  std::string s;
  for (const auto& unit : read.alignment().cigar()) {
    absl::StrAppend(
        &s, unit.operation_length(),
        std::string(1, kCigarOps[static_cast<int>(unit.operation())]));
  }
  return s;
}

// Returns every field DeepVariant reads from a haplotype read.
//
// Args:
//   read: Haplotype read to format.
std::string Describe(const nucleus::ReadStruct& read) {
  return absl::StrCat(read.fragment_name, " ",
                      read.alignment.position.reference_name, ":",
                      read.alignment.position.position, " ", CigarString(read),
                      " ", read.aligned_sequence);
}
std::string Describe(const std::shared_ptr<nucleus::ReadStruct>& read) {
  return Describe(*read);
}
std::string Describe(const nucleus::genomics::v1::Read& read) {
  return absl::StrCat(read.fragment_name(), " ",
                      read.alignment().position().reference_name(), ":",
                      read.alignment().position().position(), " ",
                      CigarString(read), " ", read.aligned_sequence());
}

// Returns the ReadStruct or Read proto referenced by `r`.
const nucleus::ReadStruct& Deref(
    const std::shared_ptr<nucleus::ReadStruct>& r) {
  return *r;
}
const nucleus::genomics::v1::Read& Deref(const nucleus::genomics::v1::Read& r) {
  return r;
}

// Returns the end coordinate of `read` used by the deleted legacy
// `nucleus::GbzReader` region cache (`ReadStart(read) +
// aligned_sequence.size()`).
int64_t LegacyCacheEnd(const nucleus::ReadStruct& read) {
  return nucleus::ReadStart(read) +
         static_cast<int64_t>(read.aligned_sequence.size());
}
int64_t LegacyCacheEnd(const nucleus::genomics::v1::Read& read) {
  return nucleus::ReadStart(read) +
         static_cast<int64_t>(read.aligned_sequence().size());
}

// Query window size, reader context, and distance between consecutive window
// starts, all in bp. `stride == window` tiles the interval as a single
// make_examples shard with contiguous regions does; a larger stride mimics a
// sharded run, where one shard sees regions far apart.
//
// `legacy_cache_hits` is the number of windows in the golden file where the
// deleted legacy `nucleus::GbzReader` served cached reads from an earlier
// window (`range` inside `[legacy_cache_start + 300, legacy_cache_end - 300]`)
// instead of querying the graph for `range`.
struct WindowParams {
  int window;
  int context;
  int stride;
  int legacy_cache_hits;
};

// Builds the lookup key for `(params, range)` in the golden dataset.
//
// Args:
//   params: Window size, context, and stride parameters.
//   range: Genomic interval being queried.
std::string WindowKey(const WindowParams& params,
                      const nucleus::genomics::v1::Range& range) {
  return absl::StrCat(params.window, "\t", params.context, "\t", params.stride,
                      "\t", range.reference_name(), ":", range.start(), "-",
                      range.end());
}

// Golden reads captured from the deleted legacy nucleus::GbzReader across all
// WindowParams and kIntervals.
struct GoldenDataset {
  // Unique allele strings "<contig>:<pos> <cigar> <aligned_sequence>".
  std::vector<std::string> alleles;
  // Unique window read sets; each element is the ordered list of Describe()
  // strings ("haplotype_<k> <contig>:<pos> <cigar> <aligned_sequence>") for a
  // window.
  std::vector<std::vector<std::string>> read_sets;
  // Maps WindowKey(params, range) to an index in `read_sets`.
  absl::flat_hash_map<std::string, size_t> window_to_set_idx;
};

// Loads the compressed golden TSV file captured from the legacy
// nucleus::GbzReader.
//
// File format:
//   # comment lines
//   A\t<contig>:<pos> <cigar> <aligned_sequence>
//   S\t<hap_idx>:<allele_idx>,<hap_idx>:<allele_idx>,...
//   W\t<window>\t<context>\t<stride>\t<contig>:<start>-<end>\t<set_idx>
//
// Args:
//   golden_path: Full path to the gzip-compressed golden TSV file.
//   out: Output GoldenDataset struct populated on success.
void LoadGoldenDataset(const std::string& golden_path, GoldenDataset* out) {
  nucleus::StatusOr<std::unique_ptr<nucleus::TextReader>> reader_or =
      nucleus::TextReader::FromFile(golden_path);
  ASSERT_TRUE(reader_or.ok()) << reader_or.status().ToString();
  std::unique_ptr<nucleus::TextReader> reader =
      std::move(reader_or).ConsumeValueOrDie();

  while (true) {
    nucleus::StatusOr<std::string> line_or = reader->ReadLine();
    if (!line_or.ok()) {
      ASSERT_TRUE(nucleus::IsOutOfRange(line_or.status()))
          << line_or.status().ToString();
      break;
    }
    absl::string_view line = line_or.ValueOrDie();
    if (line.empty() || line[0] == '#') {
      continue;
    }
    if (absl::ConsumePrefix(&line, "A\t")) {
      out->alleles.emplace_back(line);
    } else if (absl::ConsumePrefix(&line, "S\t")) {
      std::vector<std::string> reads;
      if (!line.empty()) {
        for (absl::string_view pair_str : absl::StrSplit(line, ',')) {
          std::vector<absl::string_view> kv = absl::StrSplit(pair_str, ':');
          ASSERT_EQ(kv.size(), 2u) << "Invalid S entry: " << pair_str;
          int hap_num = 0;
          size_t allele_idx = 0;
          ASSERT_TRUE(absl::SimpleAtoi(kv[0], &hap_num));
          ASSERT_TRUE(absl::SimpleAtoi(kv[1], &allele_idx));
          ASSERT_LT(allele_idx, out->alleles.size());
          reads.push_back(absl::StrCat("haplotype_", hap_num, " ",
                                       out->alleles[allele_idx]));
        }
      }
      out->read_sets.push_back(std::move(reads));
    } else if (absl::ConsumePrefix(&line, "W\t")) {
      size_t last_tab = line.rfind('\t');
      ASSERT_NE(last_tab, absl::string_view::npos)
          << "Invalid W line: " << line;
      std::string window_key(line.substr(0, last_tab));
      size_t set_idx = 0;
      ASSERT_TRUE(absl::SimpleAtoi(line.substr(last_tab + 1), &set_idx));
      ASSERT_LT(set_idx, out->read_sets.size());
      out->window_to_set_idx.emplace(std::move(window_key), set_idx);
    } else {
      FAIL() << "Unexpected record type in golden file: " << line;
    }
  }
}

class GbzBaseReaderParityTest : public ::testing::TestWithParam<WindowParams> {
 protected:
  static void SetUpTestSuite() {
    gbz_path_ = new std::string(nucleus::GetTestData(
        "micb-kir3dl1.gbz", "deepvariant/testdata"));
    db_path_ =
        new std::string(nucleus::MakeTempFile("micb-kir3dl1.parity.gbz.db"));
    ASSERT_TRUE(gbz_base_construct(gbz_path_->c_str(), db_path_->c_str()))
        << "Failed to construct GBZ-base DB from " << *gbz_path_;

    const std::string golden_path = nucleus::GetTestData(
        kGoldenReadsFile, "deepvariant/testdata");
    golden_ = new GoldenDataset();
    LoadGoldenDataset(golden_path, golden_);
    ASSERT_EQ(golden_->alleles.size(), 2334u);
    ASSERT_EQ(golden_->read_sets.size(), 331u);
    ASSERT_EQ(golden_->window_to_set_idx.size(), 458u);
  }

  static void TearDownTestSuite() {
    delete golden_;
    delete gbz_path_;
    delete db_path_;
    golden_ = nullptr;
    gbz_path_ = nullptr;
    db_path_ = nullptr;
  }

  // Returns a GbzBaseReader on the test DB with `context`, or nullptr (after
  // recording a test failure) if it cannot be created.
  //
  // Args:
  //   context: Number of base pairs by which to expand each query interval.
  static std::unique_ptr<GbzBaseReader> CreateReader(int context) {
    auto reader_or = GbzBaseReader::Create(*db_path_, kSample, context);
    EXPECT_TRUE(reader_or.ok()) << reader_or.status();
    return reader_or.ok() ? std::move(reader_or).value() : nullptr;
  }

  // Queries each interval with windows of `params` in genomic order and checks
  // that:
  // - on every window where the deleted legacy `nucleus::GbzReader` missed its
  //   region cache and queried the graph directly, `query_actual(range)`
  //   returns the exact golden reads (`actual == expected`);
  // - on the `params.legacy_cache_hits` windows where the legacy reader served
  //   cached reads from an earlier window (`range` inside
  //   `[legacy_cache_start + 300, legacy_cache_end - 300]`), the golden entry
  //   matches `legacy_cached`.
  //
  // Args:
  //   params: Window, context, stride, and expected legacy cache-hit count.
  //   query_actual: Callable taking a Range and returning GbzBaseReader's
  //     absl::StatusOr<std::vector<R>>.
  template <typename ActualQuery>
  static void ExpectSameReads(const WindowParams& params,
                              ActualQuery query_actual) {
    int windows_with_reads = 0;
    int legacy_cache_hits = 0;
    for (const Interval& interval : kIntervals) {
      std::vector<std::string> legacy_cached;
      int64_t legacy_cache_start = 0;
      int64_t legacy_cache_end = 0;
      for (int64_t start = interval.start; start < interval.end;
           start += params.stride) {
        const auto range = nucleus::MakeRange(
            interval.contig, start,
            std::min<int64_t>(start + params.window, interval.end));
        SCOPED_TRACE(absl::StrCat(range.reference_name(), ":", range.start(),
                                  "-", range.end()));
        const std::string key = WindowKey(params, range);
        auto it = golden_->window_to_set_idx.find(key);
        ASSERT_NE(it, golden_->window_to_set_idx.end())
            << "Missing golden entry for window: " << key;
        const std::vector<std::string>& expected =
            golden_->read_sets[it->second];

        auto actual_or = query_actual(range);
        ASSERT_TRUE(actual_or.ok()) << actual_or.status();
        std::vector<std::string> actual;
        actual.reserve(actual_or->size());
        for (const auto& read : *actual_or) {
          actual.push_back(Describe(read));
        }
        const bool legacy_hit = legacy_cache_end > legacy_cache_start + 600 &&
                                range.start() >= legacy_cache_start + 300 &&
                                range.end() <= legacy_cache_end - 300;
        if (legacy_hit) {
          ++legacy_cache_hits;
          ASSERT_EQ(expected, legacy_cached);
        } else {
          ASSERT_EQ(actual, expected);
          legacy_cached = actual;
          legacy_cache_start = 0;
          legacy_cache_end = 0;
          for (const auto& read : *actual_or) {
            legacy_cache_start = std::max<int64_t>(
                legacy_cache_start, nucleus::ReadStart(Deref(read)));
            legacy_cache_end = std::max<int64_t>(legacy_cache_end,
                                                 LegacyCacheEnd(Deref(read)));
          }
        }
        windows_with_reads += !actual.empty();
      }
    }
    EXPECT_EQ(legacy_cache_hits, params.legacy_cache_hits);
    // Guards against a vacuous pass if the graph stops matching the intervals.
    EXPECT_GT(windows_with_reads, 0);
  }

  static std::string* gbz_path_;
  static std::string* db_path_;
  static GoldenDataset* golden_;
};

std::string* GbzBaseReaderParityTest::gbz_path_ = nullptr;
std::string* GbzBaseReaderParityTest::db_path_ = nullptr;
GoldenDataset* GbzBaseReaderParityTest::golden_ = nullptr;

// ReadStruct path (QueryReadStruct), used by make_examples.
TEST_P(GbzBaseReaderParityTest, SameReadStructsAsLegacyGbzReader) {
  const WindowParams& params = GetParam();
  std::unique_ptr<GbzBaseReader> reader = CreateReader(params.context);
  ASSERT_NE(reader, nullptr);
  ExpectSameReads(params, [&](const nucleus::genomics::v1::Range& r) {
    return reader->QueryReadStruct(r);
  });
}

// make_examples modifies returned ReadStructs in place (e.g. read normalization
// and HP tagging). Each QueryReadStruct call allocates fresh ReadStructs so a
// repeated query does not see the caller's edits to earlier results.
TEST_P(GbzBaseReaderParityTest, RepeatedQueriesIgnoreCallerEdits) {
  const WindowParams& params = GetParam();
  std::unique_ptr<GbzBaseReader> reader = CreateReader(params.context);
  ASSERT_NE(reader, nullptr);
  ExpectSameReads(params, [&](const nucleus::genomics::v1::Range& r) {
    auto first_or = reader->QueryReadStruct(r);
    if (first_or.ok()) {
      for (const auto& read : *first_or) {
        read->alignment.position.position += 1;
        read->aligned_sequence.clear();
        read->alignment.cigar.clear();
      }
    }
    return reader->QueryReadStruct(r);
  });
}

// Proto path (Query). The golden reads were captured via legacy
// QueryReadStruct; legacy Query returned the same reads (checked by this test
// against the live legacy reader before it was deleted).
TEST_P(GbzBaseReaderParityTest, SameReadProtosAsLegacyGbzReader) {
  const WindowParams& params = GetParam();
  std::unique_ptr<GbzBaseReader> reader = CreateReader(params.context);
  ASSERT_NE(reader, nullptr);
  ExpectSameReads(params, [&](const nucleus::genomics::v1::Range& r) {
    return reader->Query(r);
  });
}

// (window, context, stride, legacy_cache_hits):
// - DeepVariant's default partition_size for window and context, with
//   contiguous windows (1 legacy cache hit out of 28) and a sharded stride
//   (0 legacy cache hits).
// - Small windows with a large context, where the legacy reader hit its cache
//   on 100 of 138 windows.
// - Small windows with a small context, which never hit the legacy cache.
// - partition_size=5000 for window and context, as used for pangenome phasing.
INSTANTIATE_TEST_SUITE_P(WindowsAndContexts, GbzBaseReaderParityTest,
                         ::testing::Values(WindowParams{1000, 1000, 1000, 1},
                                           WindowParams{1000, 1000, 3000, 0},
                                           WindowParams{200, 1000, 200, 100},
                                           WindowParams{100, 50, 100, 0},
                                           WindowParams{5000, 5000, 5000, 0}));

}  // namespace
}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
