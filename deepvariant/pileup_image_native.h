/*
 * Copyright 2017 Google LLC.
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

#ifndef LEARNING_GENOMICS_DEEPVARIANT_PILEUP_IMAGE_NATIVE_H_
#define LEARNING_GENOMICS_DEEPVARIANT_PILEUP_IMAGE_NATIVE_H_

#include <memory>
#include <string>
#include <vector>

#include "deepvariant/deep_variant_call_struct.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include "absl/container/btree_set.h"
#include "absl/container/flat_hash_set.h"
#include "absl/log/check.h"
#include "absl/log/log.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/util/proto_ptr.h"
#include "google/protobuf/repeated_ptr_field.h"

namespace learning {
namespace genomics {
namespace deepvariant {

using std::string;

constexpr unsigned char kChannelValue255 = 255;
constexpr unsigned char kChannelValue200 = 200;
// Different ways alt aligned reads can be expressed.
// This enum matches flag values in make_example_options.
// It helps to avoid string comparison in performance critical parts.
enum AltAlignedPileup {
  kNone = 0,
  kBaseChannels = 1,
  kDiffChannels = 2,
  kRows = 3,
  kSingleRow = 4,
};

template <class T>
std::vector<T> ToVector(const google::protobuf::RepeatedPtrField<T> container) {
  return std::vector<T>(std::make_move_iterator(container.begin()),
                        std::make_move_iterator(container.end()));
}

struct ImageRow {
  int width;
  int num_channels;
  std::vector<DeepVariantChannelEnum> channel_enums;
  std::vector<std::vector<unsigned char>> channel_data;

  int Width() const;
  explicit ImageRow(int width, int num_channels);
  bool operator==(const ImageRow& other) const {
    if (channel_enums != other.channel_enums) {
      LOG(INFO) << "ImageRow channel_enums mismatch";
    }
    if (channel_data != other.channel_data) {
      LOG(INFO) << "ImageRow channel_data mismatch";
    }
    return width == other.width && num_channels == other.num_channels &&
           channel_enums == other.channel_enums &&
           channel_data == other.channel_data;
  }
};

// Gets the `AltAlignedPileup` enum for the corresponding string name.
AltAlignedPileup GetAltAlignedPileup(std::string alt_aligned_pileup_name);

// Returns the index in `ImageRow::channel_data` of the channel that
// alt-aligned pileups copy from the alt image rows: `base_differs_from_ref` for
// diff_channels and `read_base` for base_channels. It is looked up in
// `options.pic_options().channels()`, skipping names without an ImageRow
// channel (the *_alternate_allele_* names), because some channels can be left
// out (e.g. base_quality with --strip_base_quality_scores). Returns -1 for
// other alt_aligned_pileup values.
int GetAltAlignedChannelIndex(const MakeExamplesOptions& options);

// Returns the alt_aligned_pileup setting for a specific sample. If the setting
// for the sample is empty, the global setting is used.
AltAlignedPileup GetSampleAltAlignedPileup(
    AltAlignedPileup global_alt_aligned_pileup,
    std::string sample_alt_aligned_pileup_name);

// Returns the alt_image row indices to use in the pileup image for a specific
// sample. If the sample specifies its own `alt_aligned_pileup` setting,
// that one is used instead of the global setting.
std::vector<int> GetSampleAltImageRowIndices(
    AltAlignedPileup global_alt_aligned_pileup,
    std::string sample_alt_aligned_pileup_name,
    absl::Span<const std::string> alt_combination);

// Calculates the total height of the pileup image across all samples, given
// the global `alt_aligned_pileup` and each sample's `alt_aligned_pileup`
// setting.
int CalculatePileupImageHeight(const MakeExamplesOptions& options);

// Partitions read indices by the allele each read supports in
// `dv_call.allele_support()`. Reads not listed under any allele form one more
// partition (assumed to support the reference). A read listed under several
// alleles goes to the allele whose key sorts first.
absl::btree_set<absl::btree_set<int>> GetReadIndicesAllelePartition(
    const DeepVariantCallStruct& dv_call,
    const std::vector<const ::nucleus::ReadStruct*>& reads);

// For callers that still pass protos (tests, pybind); converts with FromProto.
absl::btree_set<absl::btree_set<int>> GetReadIndicesAllelePartition(
    const DeepVariantCall& dv_call,
    const std::vector<const ::nucleus::ReadStruct*>& reads);

class PileupImageEncoderNative {
 public:
  // All channel enums that will be processed by this PileupImageEncoder
  std::vector<DeepVariantChannelEnum> channel_enums_;

  // Essential API methods.
  explicit PileupImageEncoderNative(const PileupImageOptions& options);

  // Return all the channels in this image, as a list of enums.
  std::vector<DeepVariantChannelEnum> AllChannelsEnum(
      absl::string_view alt_aligned_representation);

  // Create read pileup image section for one sample. Returns a vector of size
  // `pileup_height` where `rows[0]` (when `pileup_height > 0`) and all
  // populated rows are non-null, and trailing empty rows are `nullptr`.
  std::vector<std::unique_ptr<ImageRow>> BuildPileupForOneSample(
      const DeepVariantCallStruct& dv_call, const string& ref_bases,
      const std::vector<const ::nucleus::ReadStruct*>& reads,
      int image_start_pos, const std::vector<std::string>& alt_alleles,
      const SampleOptions& sample_options, float mean_coverage,
      // Contains original alignment positions for trimmed reads. This array has
      // the same order as reads.
      const std::vector<int64_t>* alignment_positions = nullptr,
      const absl::flat_hash_set<DeepVariantChannelEnum>&
          channels_enum_to_blank = {});

  // For callers that still pass protos (tests, pybind); converts with
  // FromProto.
  std::vector<std::unique_ptr<ImageRow>> BuildPileupForOneSample(
      const DeepVariantCall& dv_call, const string& ref_bases,
      const std::vector<const ::nucleus::ReadStruct*>& reads,
      int image_start_pos, const std::vector<std::string>& alt_alleles,
      const SampleOptions& sample_options, float mean_coverage,
      const std::vector<int64_t>* alignment_positions = nullptr,
      const absl::flat_hash_set<DeepVariantChannelEnum>&
          channels_enum_to_blank = {});

  // Simple wrapper around BuildPileupForOneSample that allows us to efficiently
  // pass large protobufs in from Python. Simply unwraps the ConstProtoPtr
  // objects and calls BuildPileupForOneSample().
  std::vector<std::unique_ptr<ImageRow>> BuildPileupForOneSamplePython(
      const nucleus::ConstProtoPtr<
          const learning::genomics::deepvariant::DeepVariantCall>&
          wrapped_dv_call,
      const string& ref_bases,
      const std::vector<const nucleus::ReadStruct*>& reads, int image_start_pos,
      const std::vector<std::string>& alt_alleles,
      const SampleOptions& sample_options) {
    return BuildPileupForOneSample(*(wrapped_dv_call.p_), ref_bases, reads,
                                   image_start_pos, alt_alleles, sample_options,
                                   /*mean_coverage=*/0.0);
  }

  // Encode one read into a row of pixels for our image.
  std::unique_ptr<ImageRow> EncodeRead(
      const DeepVariantCallStruct& dv_call, absl::string_view ref_bases,
      const nucleus::ReadStruct& read, int image_start_pos,
      const std::vector<std::string>& alt_alleles,
      const absl::flat_hash_set<DeepVariantChannelEnum>&
          channels_enum_to_blank = {});

  // For callers that still pass protos (tests, pybind); converts with
  // FromProto.
  std::unique_ptr<ImageRow> EncodeRead(
      const learning::genomics::deepvariant::DeepVariantCall& dv_call,
      absl::string_view ref_bases, const nucleus::ReadStruct& read,
      int image_start_pos, const std::vector<std::string>& alt_alleles,
      const absl::flat_hash_set<DeepVariantChannelEnum>&
          channels_enum_to_blank = {});

  // Simple wrapper around EncodeRead that allows us to efficiently pass large
  // protobufs in from Python. Simply unwraps the ConstProtoPtr objects and
  // calls EncodeRead().
  std::unique_ptr<ImageRow> EncodeReadPython(
      const nucleus::ConstProtoPtr<
          const learning::genomics::deepvariant::DeepVariantCall>&
          wrapped_dv_call,
      absl::string_view ref_bases, const nucleus::ReadStruct* wrapped_read,
      int image_start_pos, const std::vector<std::string>& alt_alleles) {
    return EncodeRead(*(wrapped_dv_call.p_), ref_bases, *(wrapped_read),
                      image_start_pos, alt_alleles);
  }

  // Encode the reference bases into a single row of pixels.
  std::unique_ptr<ImageRow> EncodeReference(const string& ref_bases);

 private:
  int GetHapIndex(const nucleus::ReadStruct& read);

  const PileupImageOptions options_;
};

// Converting a vector<ImageRow> into a 3-d vector where channels are stored in
// the lowest dimension. Special processing is required for alt aligned
// channels.
// * --alt_aligned_pileup=diff_channels Add the base_differs_from_ref channel
// of both alts as channels.
// * --alt_aligned_pileup=base_channels Add the read_base channel (bases ATCG)
// of both alts as channels.
// * --alt_aligned_pileup=rows alt aligned data is stored as extra rows.
// * --alt_aligned_pileup=single_row alt aligned data is stored as a single row.
//
// TODO: Consolidate streaming examples and normal examples so
// that we don't need to use the template anymore.
template <class T>
int FillPileupArray(
    absl::Span<const std::unique_ptr<ImageRow>> image,
    absl::Span<const std::vector<std::unique_ptr<ImageRow>>> alt_image,
    AltAlignedPileup alt_aligned_representation, int alt_channel_index,
    T* pileup_array, int buffer_size, int buffer_pos = 0,
    absl::Span<const int> alt_image_row_indices = {}) {
  // `alt_channel_index` is the alt image channel to copy into the alt-aligned
  // channels (see GetAltAlignedChannelIndex). It is only used for
  // diff_channels and base_channels.

  // Trailing empty (all-zero) rows are represented as nullptr entries
  // to avoid unnecessary allocations;
  // FillPileupArray zeros out nullptr rows directly in the output buffer.
  if (image.empty()) {
    return buffer_pos;
  }
  const int width = image[0]->Width();
  const int num_channels = image[0]->channel_data.size();
  const bool need_alt_alignment =
      alt_aligned_representation == AltAlignedPileup::kBaseChannels ||
      alt_aligned_representation == AltAlignedPileup::kDiffChannels;
  if (need_alt_alignment) {
    CHECK_EQ(alt_image.size(), 2);
    CHECK_GE(alt_channel_index, 0);
    CHECK_LT(alt_channel_index, num_channels);
  }
  for (const auto& one_alt_image : alt_image) {
    if (!one_alt_image.empty()) {
      CHECK_EQ(one_alt_image.size(), image.size());
    }
  }
  for (int row = 0; row < image.size(); row++) {
    const bool ref_row_empty =
        image[row] == nullptr || image[row]->channel_data.empty();
    const bool alt0_row_empty = !need_alt_alignment || alt_image[0].empty() ||
                                alt_image[0][row] == nullptr ||
                                alt_image[0][row]->channel_data.empty();
    const bool alt1_row_empty = !need_alt_alignment || alt_image[1].empty() ||
                                alt_image[1][row] == nullptr ||
                                alt_image[1][row]->channel_data.empty();
    if (ref_row_empty && alt0_row_empty && alt1_row_empty) {
      const int row_channels = num_channels + (need_alt_alignment ? 2 : 0);
      const int row_size = width * row_channels;
      CHECK_LE(buffer_pos + row_size, buffer_size);
      auto* const fill_from = &(*pileup_array)[buffer_pos];
      std::fill(fill_from, fill_from + row_size, static_cast<unsigned char>(0));
      buffer_pos += row_size;
      continue;
    }
    for (int column = 0; column < width; column++) {
      if (!ref_row_empty) {
        // Lower dimension is a channel data. Here we iterate all channels to
        // fill one position of the pileup image.
        for (int channel = 0; channel < num_channels; channel++) {
          CHECK_LT(buffer_pos, buffer_size);
          (*pileup_array)[buffer_pos] =
              image[row]->channel_data[channel][column];
          buffer_pos++;
        }
      } else {
        CHECK_LE(buffer_pos + num_channels, buffer_size);
        auto* const fill_from = &(*pileup_array)[buffer_pos];
        std::fill(fill_from, fill_from + num_channels,
                  static_cast<unsigned char>(0));
        buffer_pos += num_channels;
      }
      // Fill alt aligned channels if needed.
      if (need_alt_alignment) {
        unsigned char alt_aligned_channel_1_value = 0;
        if (!alt0_row_empty) {
          alt_aligned_channel_1_value =
              alt_image[0][row]->channel_data[alt_channel_index][column];
        }
        CHECK_LT(buffer_pos, buffer_size);
        // Fill alt aligned channel 1.
        (*pileup_array)[buffer_pos] = alt_aligned_channel_1_value;
        buffer_pos++;
        // Fill alt aligned channel 2.
        if (alt_image[1].empty()) {
          // Fill with alt aligned channel 1 if alt2 is empty.
          CHECK_LT(buffer_pos, buffer_size);
          (*pileup_array)[buffer_pos] = alt_aligned_channel_1_value;
          buffer_pos++;
        } else if (alt1_row_empty) {
          CHECK_LT(buffer_pos, buffer_size);
          (*pileup_array)[buffer_pos] = 0;
          buffer_pos++;
        } else {
          CHECK_LT(buffer_pos, buffer_size);
          (*pileup_array)[buffer_pos] =
              alt_image[1][row]->channel_data[alt_channel_index][column];
          buffer_pos++;
        }
      }  // if need_alt_alignment
    }  // for column
  }  // for row

  // Fill alt aligned channels as rows given by alt_image_row_indices.
  for (const int active_alt_image_index : alt_image_row_indices) {
    CHECK_LT(active_alt_image_index, alt_image.size());
    auto& one_alt_image = alt_image[active_alt_image_index];
    if (one_alt_image.empty()) {
      CHECK_LT(buffer_pos, buffer_size);
      auto pos_offset_to_end = image.size() * width * num_channels;
      CHECK_LE(buffer_pos + pos_offset_to_end, buffer_size);
      auto* const fill_from = &(*pileup_array)[buffer_pos];
      std::fill(fill_from, fill_from + pos_offset_to_end,
                static_cast<unsigned char>(0));
      buffer_pos += pos_offset_to_end;
      continue;
    }
    for (int row = 0; row < image.size(); row++) {
      if (one_alt_image[row] == nullptr ||
          one_alt_image[row]->channel_data.empty()) {
        const int row_size = width * num_channels;
        CHECK_LE(buffer_pos + row_size, buffer_size);
        auto* const fill_from = &(*pileup_array)[buffer_pos];
        std::fill(fill_from, fill_from + row_size,
                  static_cast<unsigned char>(0));
        buffer_pos += row_size;
        continue;
      }
      for (int column = 0; column < one_alt_image[row]->Width(); column++) {
        // Lower dimension is a channel data. Here we iterate all channels
        // to fill one position of the pileup image.
        for (int channel = 0; channel < one_alt_image[row]->channel_data.size();
             channel++) {
          CHECK_LT(buffer_pos, buffer_size);
          (*pileup_array)[buffer_pos] =
              one_alt_image[row]->channel_data[channel][column];
          buffer_pos++;
        }
      }
    }
  }
  return buffer_pos;
}

// Fills the pileup array for each sample given the sample image rows,
// alt image rows, and the alt aligned pileup options per sample.
template <class T>
int FillPileupArrayBySample(
    const std::vector<std::vector<std::unique_ptr<ImageRow>>>& image_per_sample,
    const std::vector<std::vector<std::vector<std::unique_ptr<ImageRow>>>>&
        alt_image_per_sample,
    const MakeExamplesOptions& options,
    absl::Span<const std::string> alt_combination, T* pileup_array,
    int buffer_size, int buffer_pos = 0) {
  AltAlignedPileup alt_aligned_pileup =
      GetAltAlignedPileup(options.pic_options().alt_aligned_pileup());
  const int alt_channel_index = GetAltAlignedChannelIndex(options);
  for (int sample_index = 0; sample_index < options.sample_options().size();
       ++sample_index) {
    auto sample_options = options.sample_options(sample_index);
    std::vector<int> sample_alt_image_row_indices = GetSampleAltImageRowIndices(
        alt_aligned_pileup, sample_options.alt_aligned_pileup(),
        alt_combination);
    buffer_pos = FillPileupArray(
        image_per_sample[sample_index], alt_image_per_sample[sample_index],
        alt_aligned_pileup, alt_channel_index, pileup_array, buffer_size,
        buffer_pos, sample_alt_image_row_indices);
  }
  return buffer_pos;
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning

#endif  // LEARNING_GENOMICS_DEEPVARIANT_PILEUP_IMAGE_NATIVE_H_
