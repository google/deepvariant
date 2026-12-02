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
 */

#include "deepvariant/channels/insertion_length_base_differs_from_ref_channel.h"

#include <algorithm>
#include <string>
#include <vector>

#include "deepvariant/channels/channel.h"
#include "deepvariant/deep_variant_call_struct.h"
#include "deepvariant/protos/deepvariant.pb.h"

namespace learning {
namespace genomics {
namespace deepvariant {

void InsertionLengthBaseDiffersFromRefChannel::FillReadBase(
    std::vector<unsigned char>& data, int col, char read_base, char ref_base,
    int base_quality, const Read& read, int read_index,
    const DeepVariantCallStruct& dv_call,
    const std::vector<std::string>& alt_alleles, bool is_scaled_mismatch,
    int op_len) {
  bool matches_ref = (read_base == ref_base);
  data[col] = MatchesRefColor(matches_ref, is_scaled_mismatch, op_len);
}

void InsertionLengthBaseDiffersFromRefChannel::FillReadBase(
    std::vector<unsigned char>& data, int col, char read_base, char ref_base,
    int base_quality, const Read& read, int read_index,
    const DeepVariantCallStruct& dv_call,
    const std::vector<std::string>& alt_alleles) {
  FillReadBase(data, col, read_base, ref_base, base_quality, read, read_index,
               dv_call, alt_alleles, false, 1);
}

void InsertionLengthBaseDiffersFromRefChannel::FillRefBase(
    std::vector<unsigned char>& ref_data, int col, char ref_base,
    const std::string& ref_bases) {
  ref_data[col] = MatchesRefColor(true);
}

// Returns a value based on whether the current read base matched the
// reference base it was compared to.
int InsertionLengthBaseDiffersFromRefChannel::MatchesRefColor(
    bool base_matches_ref, bool is_scaled_mismatch, int op_len) {
  if (base_matches_ref) {
    return static_cast<int>(kMaxPixelValueAsFloat *
                            options_.reference_matching_read_alpha());
  }

  if (is_scaled_mismatch) {
    float ref_max_insertion_length =
        options_.base_differs_from_ref_max_insertion_length() > 0
            ? static_cast<float>(
                  options_.base_differs_from_ref_max_insertion_length())
            : 10.0f;
    float ref_min_insertion_length = 1.0f;

    constexpr float kMinInsertionAlpha = 0.5f;
    constexpr float kMaxInsertionAlpha = 1.0f;

    const float clamped_op_len =
        std::clamp(static_cast<float>(op_len), ref_min_insertion_length,
                   ref_max_insertion_length);

    float insertion_scaled_mismatch_alpha;
    if (ref_max_insertion_length > ref_min_insertion_length) {
      insertion_scaled_mismatch_alpha =
          kMinInsertionAlpha +
          (kMaxInsertionAlpha - kMinInsertionAlpha) *
              (clamped_op_len - ref_min_insertion_length) /
              (ref_max_insertion_length - ref_min_insertion_length);
    } else {
      insertion_scaled_mismatch_alpha = kMaxInsertionAlpha;
    }

    return static_cast<int>(kMaxPixelValueAsFloat *
                            insertion_scaled_mismatch_alpha);
  }

  return static_cast<int>(kMaxPixelValueAsFloat *
                          options_.reference_mismatching_read_alpha());
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
