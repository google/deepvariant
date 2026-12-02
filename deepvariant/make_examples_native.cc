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

#include "deepvariant/make_examples_native.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "deepvariant/alt_aligned_pileup_lib.h"
#include "deepvariant/deep_variant_call_struct.h"
#include "deepvariant/pileup_image_native.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include "absl/container/flat_hash_map.h"
#include "absl/container/flat_hash_set.h"
#include "absl/log/check.h"
#include "absl/log/log.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/example_writer.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/io/reference.h"
#include "third_party/nucleus/io/variant_struct.h"
#include "third_party/nucleus/protos/fasta.pb.h"
#include "third_party/nucleus/protos/struct.pb.h"
#include "tensorflow/core/example/example.pb.h"
#include "tensorflow/core/example/feature.pb.h"
#include "re2/re2.h"

namespace learning {
namespace genomics {
namespace deepvariant {

using Variant = nucleus::VariantStruct;
using Range = nucleus::RangeStruct;
using Read = nucleus::ReadStruct;

constexpr int kDefaultMinimumReadOverlap = 15;

// ExamplesGenerator is initialized once per each make_examples instance.
ExamplesGenerator::ExamplesGenerator(
    const MakeExamplesOptions& options,
    const std::unordered_map<std::string, std::string>& example_filenames,
    bool test_mode)
    : options_(options), pileup_image_(options_.pic_options()) {
  // Initialize samples.
  for (const auto& sample_options_for_one_sample : options_.sample_options()) {
    samples_[sample_options_for_one_sample.role()] =
        Sample(sample_options_for_one_sample);
    samples_[sample_options_for_one_sample.role()].needs_alt_alignment =
        SampleNeedsAltAlignment(sample_options_for_one_sample);
    // Blank out specified channels.
    for (int i = 0;
         i < sample_options_for_one_sample.channels_enum_to_blank_size(); ++i) {
      samples_[sample_options_for_one_sample.role()]
          .channels_enum_to_blank.insert(
              sample_options_for_one_sample.channels_enum_to_blank(i));
    }
    // Blank out all channels for the specified variant types.
    for (int i = 0;
         i < sample_options_for_one_sample.variant_types_to_blank_size(); ++i) {
      switch (sample_options_for_one_sample.variant_types_to_blank(i)) {
        case SampleOptions::VARIANT_TYPE_SNP:
          samples_[sample_options_for_one_sample.role()]
              .encoded_variant_types_to_blank.insert(EncodedVariantType::kSnp);
          break;
        case SampleOptions::VARIANT_TYPE_INDEL:
          samples_[sample_options_for_one_sample.role()]
              .encoded_variant_types_to_blank.insert(
                  EncodedVariantType::kIndel);
          break;
        default:
          LOG(WARNING) << "Unknown variant type to blank will be ignored: "
                       << sample_options_for_one_sample.variant_types_to_blank(
                              i);
          break;
      }
    }
  }
  half_width_ = (options_.pic_options().width() - 1) / 2;
  alt_aligned_pileup_ =
      GetAltAlignedPileup(options_.pic_options().alt_aligned_pileup());
  pileup_image_height_ = CalculatePileupImageHeight(options_);

  if (test_mode) {
    return;
  }
  // Initialize reference reader.
  // We should always have reference name set up, except for some unit tests.
  // This code will fail if reference is not set up or cannot be loaded.
  nucleus::genomics::v1::FastaReaderOptions fasta_reader_options;
  std::string fasta_path = options_.reference_filename();
  fasta_reader_options.set_keep_true_case(false);
  std::string fai_path = absl::StrCat(fasta_path, ".fai");
  ref_reader_ = std::move(
      nucleus::IndexedFastaReader::FromFile(fasta_path, fai_path).ValueOrDie());

  // Initialize Example writers for each sample.
  for (auto& [role, sample] : samples_) {
    if (sample.sample_options.skip_output_generation()) {
      continue;
    }
    auto it = example_filenames.find(role);
    if (it == example_filenames.end()) {
      LOG(INFO) << "Example filename not found for role: " << role;
      continue;
    }
    sample.writer = std::make_unique<nucleus::ExampleWriter>(it->second);
    if (!sample.writer->status().ok()) {
      LOG(FATAL) << "Failed to create Example writer for " << it->second;
    }
  }
}

ExamplesGenerator::~ExamplesGenerator() {
  for (auto& [role, sample] : samples_) {
    if (sample.sample_options.skip_output_generation()) {
      continue;
    }
    if (sample.writer != nullptr) {
      sample.writer->Close();
    }
  }
}

std::string GetExamplesFilename(const MakeExamplesOptions& options,
                                const Sample& sample, bool add_suffix) {
  // If make_examples is run on a single sample or in training mode then suffix
  // is not added to the output file name.
  if (options.mode() == deepvariant::MakeExamplesOptions::TRAINING ||
      !add_suffix) {
    return options.examples_filename();
  } else {
    // Add suffix to the filename.
    std::string suffix = sample.sample_options.role();
    std::string file_name_with_suffix = options.examples_filename();
    RE2::Replace(
        &file_name_with_suffix, ".tfrecord",
        absl::StrCat("_", suffix, ".tfrecord"));
    return file_name_with_suffix;
  }
}

int64_t ReadNonSkipOverlapLen(const nucleus::ReadStruct& read,
                              const nucleus::RangeStruct& region) {
  if (read.alignment.position.reference_name != region.reference_name) {
    return 0;
  }
  int64_t ref_pos = read.alignment.position.position;
  int64_t overlap = 0;
  for (const nucleus::CigarOp& op : read.alignment.cigar) {
    if (ref_pos >= region.end) break;
    switch (op.operation) {
      case nucleus::CigarOpType::ALIGNMENT_MATCH:
      case nucleus::CigarOpType::DELETE:
      case nucleus::CigarOpType::SEQUENCE_MATCH:
      case nucleus::CigarOpType::SEQUENCE_MISMATCH:
        overlap += std::max<int64_t>(
            0, std::min(ref_pos + op.operation_length, region.end) -
                   std::max(ref_pos, region.start));
        ref_pos += op.operation_length;
        break;
      case nucleus::CigarOpType::SKIP:
        ref_pos += op.operation_length;
        break;
      default:
        break;
    }
  }
  return overlap;
}

std::vector<std::vector<std::string>> ExamplesGenerator::AltAlleleCombinations(
    const DeepVariantCallStruct& candidate) const {
  const Variant& variant = candidate.variant;
  if (!candidate.make_examples_alt_allele_indices.empty()) {
    return AltAlleleCombinationsFromIndices(candidate);
  }
  std::vector<std::vector<std::string>> alt_combinations;
  switch (options_.pic_options().multi_allelic_mode()) {
    case deepvariant::PileupImageOptions::UNSPECIFIED:
      LOG(FATAL) << "multi_allelic_mode cannot be UNSPECIFIED";
      break;
    case deepvariant::PileupImageOptions::NO_HET_ALT_IMAGES:
      for (const std::string& alt : variant.alternate_bases) {
        alt_combinations.push_back({alt});
      }
      break;
    case deepvariant::PileupImageOptions::ADD_HET_ALT_IMAGES:
      {
      std::vector<std::string> alts = {variant.reference_bases};
      alts.insert(alts.end(), variant.alternate_bases.begin(),
                  variant.alternate_bases.end());
      for (int i = 0; i < alts.size(); ++i) {
        for (int j = i + 1; j < alts.size(); ++j) {
          std::vector<std::string> one_combination;
          // Ref allele is not used in combinations.
          if (i > 0) {
            one_combination.push_back(alts[i]);
          }
          one_combination.push_back(alts[j]);
          alt_combinations.push_back(std::move(one_combination));
        }
      }
    } break;
    default:
      LOG(FATAL) << "Unknown value is specified for PileupImageOptions";
  }
  return alt_combinations;
}

// Generate all combinations of alt alleles given the indices of the alt alleles
// provided in the DeepVariantCallStruct.
std::vector<std::vector<std::string>>
ExamplesGenerator::AltAlleleCombinationsFromIndices(
    const DeepVariantCallStruct& candidate) const {
  const Variant& variant = candidate.variant;
  std::vector<std::vector<std::string>> alt_combinations;
  const std::vector<std::string>& alts = variant.alternate_bases;
  switch (options_.pic_options().multi_allelic_mode()) {
    case deepvariant::PileupImageOptions::UNSPECIFIED:
      LOG(FATAL) << "multi_allelic_mode cannot be UNSPECIFIED";
      break;
    case deepvariant::PileupImageOptions::NO_HET_ALT_IMAGES:
      for (const auto& alt_alleles :
           candidate.make_examples_alt_allele_indices) {
        if (alt_alleles.indices.size() == 1) {
          alt_combinations.push_back({alts[alt_alleles.indices[0]]});
        }
      }
      break;
    case deepvariant::PileupImageOptions::ADD_HET_ALT_IMAGES:
      for (const auto& alt_alleles :
           candidate.make_examples_alt_allele_indices) {
        std::vector<std::string> one_combination;
        one_combination.reserve(alt_alleles.indices.size());
        for (const int alt_allele_index : alt_alleles.indices) {
          one_combination.push_back(alts[alt_allele_index]);
        }
        alt_combinations.push_back(std::move(one_combination));
      }
      break;
    default:
      LOG(FATAL) << "Unknown value is specified for PileupImageOptions";
  }
  return alt_combinations;
}

std::string ExamplesGenerator::CreateHaplotype(const Variant& variant,
                                               absl::string_view alt,
                                               int64_t* ref_start_out,
                                               int64_t* ref_end_out) const {
  int64_t var_start = variant.start;
  absl::string_view ref_bases = variant.reference_bases;
  const std::string& contig = variant.reference_name;
  int64_t var_end = var_start + ref_bases.size();

  std::string prefix = "";
  int64_t ref_start = std::max<int64_t>(var_start - half_width_, 0);
  if (ref_start < var_start) {
    prefix =
        ref_reader_->GetBases(Range{contig, ref_start, var_start}).ValueOrDie();
  }
  std::string suffix = "";
  int64_t ref_end =
      std::min(ref_reader_->Contig(contig).ValueOrDie()->n_bases(),
               var_end + half_width_);
  if (ref_end > var_end) {
    suffix =
        ref_reader_->GetBases(Range{contig, var_end, ref_end}).ValueOrDie();
  }
  *ref_start_out = ref_start;
  *ref_end_out = ref_end;

  return absl::StrCat(prefix, alt, suffix);
}


// Calculates the variant type to be encoded in a TensorFlow example.
EncodedVariantType EncodedVariantType(const Variant& variant) {
  if (variant.reference_bases.size() == 1 && !variant.alternate_bases.empty()) {
    bool all_alts_are_size_1 = true;
    for (const std::string& alt : variant.alternate_bases) {
      all_alts_are_size_1 = all_alts_are_size_1 && alt.size() == 1;
    }
    if (all_alts_are_size_1) {
      return EncodedVariantType::kSnp;
    }
  }
  if (variant.reference_bases.size() > 1) {
    return EncodedVariantType::kIndel;
  }
  for (const std::string& alt : variant.alternate_bases) {
    if (alt.size() > 1) {
      return EncodedVariantType::kIndel;
    }
  }
  return EncodedVariantType::kUnknown;
}

bool IsFallbackLabeled(const nucleus::genomics::v1::Variant& variant) {
  auto it = variant.info().find("FALLBACK_LABELED");
  return it != variant.info().end() && it->second.values_size() > 0 &&
         it->second.values(0).bool_value();
}

namespace {
bool HasAtLeastOneNonSingleBaseAllele(const Variant& variant) {
  for (const std::string& alt : variant.alternate_bases) {
    if (alt.size() > 1) return true;
  }
  return false;
}

void UpdateStats(enum EncodedVariantType variant_type,
                 const VariantLabel* label, int label_value,
                 MakeExamplesStats& stats) {
  stats.set_num_examples(stats.num_examples() + 1);
  if (variant_type == EncodedVariantType::kIndel) {
    stats.set_num_indels(stats.num_indels() + 1);
  } else {
    stats.set_num_snps(stats.num_snps() + 1);
  }

  if (label != nullptr) {
    if (label_value == 0) stats.set_num_class_0(stats.num_class_0() + 1);
    if (label_value == 1) stats.set_num_class_1(stats.num_class_1() + 1);
    if (label_value == 2) stats.set_num_class_2(stats.num_class_2() + 1);
    if (label->is_denovo) {
      stats.set_num_denovo(stats.num_denovo() + 1);
    } else {
      stats.set_num_nondenovo(stats.num_nondenovo() + 1);
    }
    if (IsFallbackLabeled(label->variant)) {
      stats.set_num_fallback_labeled(stats.num_fallback_labeled() + 1);
    }
  }
}

std::string EncodeAltAlleles(const Variant& variant,
                             absl::Span<const std::string> alt_combination,
                             absl::flat_hash_set<int>* alt_indices_set) {
  absl::flat_hash_map<std::string, int> alt_indices;
  int i = 0;
  for (const std::string& alt : variant.alternate_bases) {
    alt_indices[alt] = i;
    i++;
  }
  std::vector<int> indices;
  indices.reserve(alt_combination.size());
  for (const std::string& alt : alt_combination) {
    indices.push_back(alt_indices[alt]);
    if (alt_indices_set != nullptr) {
      alt_indices_set->insert(alt_indices[alt]);
    }
  }
  CallVariantsOutput::AltAlleleIndices alt_indices_proto;
  for (const auto& idx : indices) {
    alt_indices_proto.mutable_indices()->Add(idx);
  }
  std::string alt_indices_encoded;
  alt_indices_proto.SerializeToString(&alt_indices_encoded);
  return alt_indices_encoded;
}

std::string EncodeVariant(const Variant& variant, const VariantLabel* label) {
  std::string encoded_variant;
  if (label == nullptr) {
    variant.ToProto().SerializeToString(&encoded_variant);
  } else {  // For train examples the variant from label is used.
    label->variant.SerializeToString(&encoded_variant);
  }
  return encoded_variant;
}

}  // namespace

void ExamplesGenerator::PopulateExampleMetadata(
    tensorflow::Example& example, const Variant& variant,
    const std::string& encoded_variant,
    absl::Span<const std::string> alt_combination, MakeExamplesStats& stats,
    const std::unique_ptr<VariantLabel>& label) const {
  // Encode alt allele indices.
  absl::flat_hash_set<int> alt_indices_set;
  std::string alt_indices_encoded =
      EncodeAltAlleles(variant, alt_combination, &alt_indices_set);

  // Encode variant range.
  std::ostringstream s;
  // The string literal form looks like:
  //   reference_name:start+1-end
  // since start and end are zero-based inclusive (start) and exclusive (end),
  // while the literal form is one-based inclusive on both ends.
  s << variant.reference_name << ":" << variant.start + 1 << "-" << variant.end;
  std::string variant_range_encoded = s.str();

  // Encode features of the example.
  enum EncodedVariantType variant_type = EncodedVariantType(variant);
  (*example.mutable_features()->mutable_feature())["locus"]
      .mutable_bytes_list()
      ->add_value(std::move(variant_range_encoded));
  (*example.mutable_features()->mutable_feature())["variant/encoded"]
      .mutable_bytes_list()
      ->add_value(encoded_variant);
  (*example.mutable_features()->mutable_feature())["variant_type"]
      .mutable_int64_list()
      ->add_value(static_cast<int64_t>(variant_type));
  (*example.mutable_features()->mutable_feature())["alt_allele_indices/encoded"]
      .mutable_bytes_list()
      ->add_value(alt_indices_encoded);
  (*example.mutable_features()->mutable_feature())["sequencing_type"]
      .mutable_int64_list()
      ->add_value(options_.pic_options().sequencing_type());

  // Set the label if it is provided.
  int label_value = 0;
  if (label != nullptr) {
    label_value = label->LabelForAltAlleles(alt_indices_set);
    (*example.mutable_features()->mutable_feature())["label"]
        .mutable_int64_list()
        ->add_value(label_value);
  }

  // Set de novo feature if de novo regions are provided.
  if (!options_.denovo_regions_filename().empty() && label != nullptr) {
    (*example.mutable_features()->mutable_feature())["denovo_label"]
        .mutable_int64_list()
        ->add_value(label->is_denovo);
  }

  UpdateStats(variant_type, label.get(), label_value, stats);
}

std::string ExamplesGenerator::EncodeExample(
    std::vector<std::vector<std::unique_ptr<ImageRow>>>& image_per_sample,
    std::vector<std::vector<std::vector<std::unique_ptr<ImageRow>>>>&
        alt_image_per_sample,
    const Variant& variant, const std::string& encoded_variant,
    absl::Span<const std::string> alt_combination, MakeExamplesStats& stats,
    std::vector<int>& image_shape,
    const std::unique_ptr<VariantLabel>& label) const {
  // Height
  image_shape[0] = pileup_image_height_;
  // Width
  image_shape[1] = image_per_sample.front()[0]->Width();
  // Depth (Num Channels)
  image_shape[2] = options_.pic_options().channels().size();

  std::vector<unsigned char> data(
      image_shape[0] * image_shape[1] * image_shape[2], 0);

  // Fill in pileup image by sample.
  FillPileupArrayBySample(image_per_sample, alt_image_per_sample, options_,
                          alt_combination, &data, data.size());

  // Build the example proto with shared metadata.
  tensorflow::Example example;
  PopulateExampleMetadata(example, variant, encoded_variant, alt_combination,
                          stats, label);

  // Add image data.
  (*example.mutable_features()->mutable_feature())["image/encoded"]
      .mutable_bytes_list()
      ->add_value(data.data(), data.size());
  for (auto dim : image_shape) {
    (*example.mutable_features()->mutable_feature())["image/shape"]
        .mutable_int64_list()
        ->add_value(dim);
  }

  // Example is serialized to a string before it is written to a TFRecord.
  std::string encoded_example;
  example.SerializeToString(&encoded_example);
  return encoded_example;
}

std::string ExamplesGenerator::EncodeExampleWithoutImage(
    const Variant& variant, const std::string& encoded_variant,
    absl::Span<const std::string> alt_combination, MakeExamplesStats& stats,
    std::vector<int>& image_shape,
    const std::unique_ptr<VariantLabel>& label) const {
  // Set image shape to zeros since no image is generated.
  image_shape[0] = 0;
  image_shape[1] = 0;
  image_shape[2] = 0;

  // Build the example proto with shared metadata.
  tensorflow::Example example;
  PopulateExampleMetadata(example, variant, encoded_variant, alt_combination,
                          stats, label);

  // Add empty image data.
  (*example.mutable_features()->mutable_feature())["image/encoded"]
      .mutable_bytes_list()
      ->add_value("");
  for (auto dim : image_shape) {
    (*example.mutable_features()->mutable_feature())["image/shape"]
        .mutable_int64_list()
        ->add_value(dim);
  }

  // Example is serialized to a string before it is written to a TFRecord.
  std::string encoded_example;
  example.SerializeToString(&encoded_example);
  return encoded_example;
}

bool ExamplesGenerator::SampleNeedsAltAlignment(
    const SampleOptions& sample_options) const {
  // Right now, if any of the alt aligned channels are listed in
  // `channels_enum_to_blank` of the sample option, we'll skip alt alignment.
  // In the future, we may consider a more fine-grained approach.
  const std::vector<DeepVariantChannelEnum> alt_aligned_channels = {
    DeepVariantChannelEnum::CH_DIFF_CHANNELS_ALTERNATE_ALLELE_1,
    DeepVariantChannelEnum::CH_DIFF_CHANNELS_ALTERNATE_ALLELE_2,
    DeepVariantChannelEnum::CH_BASE_CHANNELS_ALTERNATE_ALLELE_1,
    DeepVariantChannelEnum::CH_BASE_CHANNELS_ALTERNATE_ALLELE_2
  };
  if (!sample_options.channels_enum_to_blank().empty()) {
    for (const auto& channel_enum : alt_aligned_channels) {
      for (const auto& channel_enum_to_blank :
               sample_options.channels_enum_to_blank()) {
        if (channel_enum_to_blank == channel_enum) {
          return false;
        }
      }
    }
  }
  return true;
}

bool ExamplesGenerator::NeedAltAlignment(const Variant& variant) const {
  if (options_.pic_options().alt_aligned_pileup() == "none") {
    return false;
  }
  if (options_.pic_options().types_to_alt_align() == "all") {
    return true;
  }
  if (options_.pic_options().types_to_alt_align() == "indels") {
    return variant.reference_bases.size() > 1 ||
           HasAtLeastOneNonSingleBaseAllele(variant);
  }
  return false;
}

std::string ExamplesGenerator::GetReferenceBasesForPileup(
    const Variant& variant) const {
  int64_t n_bases =
      ref_reader_->Contig(variant.reference_name).ValueOrDie()->n_bases();
  int64_t start = variant.start - half_width_;
  int64_t end = start + options_.pic_options().width();

  int64_t region_start = std::max<int64_t>(0, start);
  int64_t region_end = std::min(n_bases, end);
  Range region{variant.reference_name, region_start, region_end};
  std::string ref_bases = GetReferenceBases(region);

  if (start < 0) {
    std::string ref_bases_prefix = std::string(std::abs(start), 'N');
    ref_bases = ref_bases_prefix + ref_bases;
  }
  if (end > n_bases) {
    std::string ref_bases_suffix = std::string(end - n_bases, 'N');
    ref_bases = ref_bases + ref_bases_suffix;
  }
  return ref_bases;
}

std::string ExamplesGenerator::GetReferenceBases(const Range& region) const {
  if (ref_reader_->IsValidInterval(region)) {
    return ref_reader_->GetBases(region).ValueOrDie();
  }
  return "";
}

// Two pileup images are built, one for each alt allele. In these pileups the
// reference is replaced with the artificial haplotype, that is created by
// concatenating ref prefix, alt allele, and ref suffix. Reads are aligned to
// this haplotype instead of the reference. BuildPileupForOneSample is called
// the same way as for a normal pileup which means no special alt aligned
// processing is required in pileup_image_native library.
void ExamplesGenerator::CreateAltAlignedImages(
    const DeepVariantCallStruct& candidate,
    const std::vector<std::string>& alt_combination,
    absl::Span<const Read> trimmed_reads, int sample_order, const Range& region,
    std::vector<std::vector<std::unique_ptr<ImageRow>>>& alt_images,
    const float mean_coverage, RealignedReadsByAlt& realigned_reads_cache,
    std::vector<int64_t>* original_start_positions) {
  const auto& variant = candidate.variant;
  int image_start_pos = variant.start - half_width_;
  int alt_image_num = 0;
  CHECK(original_start_positions == nullptr ||
        original_start_positions->size() == trimmed_reads.size());

  // It is assumed that there can be 0 - 2 alt alleles in alt_combination.
  CHECK_LE(alt_combination.size(), 2);
  for (const std::string& alt : alt_combination) {
    int64_t ref_start = 0;
    int64_t ref_end = 0;
    // Create haplotype by combining reference and alt bases in the
    // middle.
    std::string haplotype = CreateHaplotype(variant, alt, &ref_start, &ref_end);
    if (haplotype.size() < options_.pic_options().width()) {
      // We need haplotype length to be the size of pilup width. In some
      // cases, for example, when variant is too close to the beginning
      // of a contig the haplotype length would be smaller than pilup
      // width. In this case we do not fill alt aligned channels.
      break;
    }
    // Realign reads to the haplotype. Realigned reads are cached per alt so
    // that alt combinations sharing an alt realign only once.
    auto [it, inserted] = realigned_reads_cache.try_emplace(alt);
    if (inserted) {
      it->second = RealignReadsToHaplotype(
          haplotype, trimmed_reads, region.reference_name, ref_start, ref_end,
          *(this->ref_reader_), this->options_);
    }
    const std::vector<Read>& realigned_reads = it->second;
    std::vector<const Read*> realigned_reads_ptrs;
    realigned_reads_ptrs.reserve(realigned_reads.size());

    // Some reads cannot be aligned to haplotype. In that case empty read is
    // inserted in realigned_reads vector. We need to remove those and modify
    // original_start_positions accordingly.
    int index = 0;
    std::vector<int64_t> start_positions_after_realignment;
    for (const auto& read : realigned_reads) {
      if (!read.aligned_sequence.empty()) {
        realigned_reads_ptrs.push_back(&read);
        start_positions_after_realignment.push_back(
            original_start_positions->at(index));
      }
      index++;
    }
    // Build alt pileup with all channels. Although, we only need one
    // channel it is easier to call BuildPileupForOneSample for all
    // channels. The runtime penalty is very small (~1.5% of runtime).
    auto sample_it =
        samples_.find(options_.sample_options(sample_order).role());
    // Get the channels to blank for this sample if any.
    auto blank_channels_set = sample_it->second.channels_enum_to_blank;
    if (sample_it->second.encoded_variant_types_to_blank.contains(
            EncodedVariantType(variant))) {
      auto channel_enum_descriptor = DeepVariantChannelEnum_descriptor();
      for (int i = 0; i < channel_enum_descriptor->value_count(); ++i) {
        blank_channels_set.insert(static_cast<DeepVariantChannelEnum>(
            channel_enum_descriptor->value(i)->number()));
      }
    }
    alt_images[alt_image_num] = pileup_image_.BuildPileupForOneSample(
        candidate, haplotype.substr(0, options_.pic_options().width()),
        realigned_reads_ptrs, image_start_pos, alt_combination,
        options_.sample_options(sample_order), mean_coverage,
        &start_positions_after_realignment, blank_channels_set);
    alt_image_num++;
  }  // for (alt in alt_combination)
}

// This function is tested by integration test in make_examples_test using the
// real data.
// For multisample cases image is created for each sample separately and all
// images are stacked into one.
void ExamplesGenerator::CreateAndWriteExamplesForCandidate(
    const DeepVariantCallStruct& candidate, const Sample& sample,
    absl::Span<const int> sample_order,
    absl::Span<const InMemoryReader> readers, MakeExamplesStats& stats,
    std::vector<int>& image_shape,
    absl::Span<const float> mean_coverage_per_sample,
    const std::unique_ptr<VariantLabel>& label) {
  const auto& variant = candidate.variant;
  // The encoded variant is identical for every alt allele combination of this
  // candidate, so serialize it once.
  const std::string encoded_variant = EncodeVariant(variant, label.get());

  // Fast path: skip all image generation work for oracle analysis.
  // We only need the variant and alt combinations to write examples with
  // empty image data. This skips BAM queries, read trimming, reference
  // lookups, and pileup construction entirely.
  if (options_.skip_image_data_for_oracle_analysis()) {
    image_shape.resize(3);
    for (const std::vector<std::string>& alt_combination :
         AltAlleleCombinations(candidate)) {
      sample.writer->Add(
          EncodeExampleWithoutImage(variant, encoded_variant, alt_combination,
                                    stats, image_shape, label),
          variant.reference_name, variant.start);
    }
    return;
  }

  int image_start_pos = variant.start - half_width_;
  // Pileup range.
  Range region{
      candidate.variant.reference_name,
      candidate.variant.start - options_.pic_options().read_overlap_buffer_bp(),
      candidate.variant.end + options_.pic_options().read_overlap_buffer_bp(),
  };
  std::string reference_bases = GetReferenceBasesForPileup(variant);
  if (reference_bases.empty()) {
    // We are at the edge of the contig, example cannot be created.
    return;
  }
  bool variant_needs_alt_alignment = NeedAltAlignment(variant);
  bool use_trimmed_reads =
      options_.trim_reads_for_pileup() || variant_needs_alt_alignment ||
      sample.sample_options.keep_only_window_spanning_reads();
  int min_trimming_overlap = kDefaultMinimumReadOverlap;
  // Alt-realigned reads per sample (keyed by sample order) and alt allele.
  absl::flat_hash_map<int, RealignedReadsByAlt> realigned_reads_cache;
  for (const std::vector<std::string>& alt_combination :
       AltAlleleCombinations(candidate)) {
    std::vector<std::vector<std::unique_ptr<ImageRow>>> ref_image_per_sample;
    std::vector<std::vector<std::vector<std::unique_ptr<ImageRow>>>>
        alt_images_per_sample;
    for (int this_sample_order : sample_order) {
      // Implementing the logic from internal#comment5.
      CHECK(this_sample_order < options_.sample_options().size());
      if (options_.sample_options(this_sample_order)
              .keep_only_window_spanning_reads()) {
        min_trimming_overlap = options_.pic_options().width();
      } else {
        min_trimming_overlap = kDefaultMinimumReadOverlap;
      }
      // All reads are trimmed if trim_reads_for_pileup is set. This allows for
      // a better runtime performance when long reads data is used.
      std::vector<Read> trimmed_reads;
      std::vector<const Read*> trimmed_reads_ptrs;
      std::vector<int64_t> original_start_positions = {};
      // We always trim reads if alt alignment is needed.
      if (use_trimmed_reads) {
        trimmed_reads = TrimReads(
            /*reads=*/readers[this_sample_order].Query(region),
            /*region=*/
            CalculateAlignmentRegion(variant, half_width_, *ref_reader_),
            /*original_alignment_positions=*/original_start_positions,
            /*min_overlap=*/min_trimming_overlap);
        trimmed_reads_ptrs.reserve(trimmed_reads.size());
        for (const auto& read : trimmed_reads) {
          trimmed_reads_ptrs.push_back(&read);
        }
      }
      auto mean_coverage = mean_coverage_per_sample[this_sample_order];
      // If trim_reads_for_pileup is set then trimmed_reads are used.
      auto sample_it =
          samples_.find(options_.sample_options(this_sample_order).role());
      // Get the channels to blank for this sample if any.
      auto blank_channels_set = sample_it->second.channels_enum_to_blank;
      if (sample_it->second.encoded_variant_types_to_blank.contains(
              EncodedVariantType(variant))) {
        auto channel_enum_descriptor = DeepVariantChannelEnum_descriptor();
        for (int i = 0; i < channel_enum_descriptor->value_count(); ++i) {
          blank_channels_set.insert(static_cast<DeepVariantChannelEnum>(
              channel_enum_descriptor->value(i)->number()));
        }
      }
      auto ref_image = pileup_image_.BuildPileupForOneSample(
          candidate, reference_bases,
          use_trimmed_reads ? std::move(trimmed_reads_ptrs)
                            : readers[this_sample_order].Query(region),
          image_start_pos, alt_combination,
          options_.sample_options(this_sample_order), mean_coverage,
          &original_start_positions, blank_channels_set);
      bool sample_needs_alt_alignment = sample_it->second.needs_alt_alignment;
      std::vector<std::vector<std::unique_ptr<ImageRow>>> alt_images(2);
      if (variant_needs_alt_alignment && sample_needs_alt_alignment) {
        CreateAltAlignedImages(candidate, alt_combination, trimmed_reads,
                               this_sample_order, region, alt_images,
                               mean_coverage,
                               realigned_reads_cache[this_sample_order],
                               &original_start_positions);
      }
      // Collect rows from all samples in ref_images.
      ref_image_per_sample.push_back(std::move(ref_image));
      alt_images_per_sample.push_back(std::move(alt_images));
    }
    sample.writer->Add(
        EncodeExample(ref_image_per_sample, alt_images_per_sample, variant,
                      encoded_variant, alt_combination, stats, image_shape,
                      label),
        variant.reference_name, variant.start);
  }
}

// Examples are generated using reads from all samples, the order of reads
// depends on the role.
// reads_per_sample contain reads for each sample. In a multisample mode reads
// are stacked according to the reads_per_sample order.
MakeExamplesStats ExamplesGenerator::WriteExamplesInRegion(
    absl::Span<const DeepVariantCallStruct* const> candidates,
    absl::Span<const std::vector<const nucleus::ReadStruct*>> reads_per_sample,
    absl::Span<const int> sample_order, const std::string& role,
    // const std::vector<VariantLabel>& labels,
    absl::Span<const float> mean_coverage_per_sample,
    std::vector<int>* image_shape) {
  CHECK(labels_.empty() || candidates.size() == labels_.size());
  auto sample_it = samples_.find(role);
  CHECK(sample_it != samples_.end()) << "Role " << role << " not found.";
  CHECK(sample_it->second.writer != nullptr)
      << "Role " << role << " does not have a writer.";

  // image_shape is the return parameter that is passed to Python. The memory
  // is handled by Python.
  image_shape->resize(3);
  // Load reads.
  std::vector<InMemoryReader> readers;
  MakeExamplesStats stats;
  // Cache reads passed from Python. The order of samples is preserved as
  // passed from the caller.
  readers.reserve(reads_per_sample.size());
  for (const auto& reads : reads_per_sample) {
    readers.push_back(InMemoryReader(InMemoryReader(reads)));
  }

  for (size_t i = 0; i < candidates.size(); i++) {
    CHECK(candidates[i] != nullptr);
    if (labels_.empty()) {
      CreateAndWriteExamplesForCandidate(
          *(candidates[i]), sample_it->second, sample_order, readers, stats,
          *image_shape, mean_coverage_per_sample, nullptr);
    } else {
      CreateAndWriteExamplesForCandidate(
          *(candidates[i]), sample_it->second, sample_order, readers, stats,
          *image_shape, mean_coverage_per_sample, labels_[i]);
    }
  }

  labels_.clear();
  return stats;
}

InMemoryReader::InMemoryReader(
    const std::vector<const nucleus::ReadStruct*>& reads)
    : reads_cache_(reads) {
  read_ends_.reserve(reads_cache_.size());
  has_skip_.reserve(reads_cache_.size());
  for (const auto* read : reads_cache_) {
    int64_t end = read->alignment.position.position;
    bool has_skip = false;
    for (const auto& op : read->alignment.cigar) {
      has_skip |= op.operation == nucleus::CigarOpType::SKIP;
      if (op.operation == nucleus::CigarOpType::ALIGNMENT_MATCH ||
          op.operation == nucleus::CigarOpType::SEQUENCE_MATCH ||
          op.operation == nucleus::CigarOpType::DELETE ||
          op.operation == nucleus::CigarOpType::SKIP ||
          op.operation == nucleus::CigarOpType::SEQUENCE_MISMATCH) {
        end += op.operation_length;
      }
    }
    read_ends_.push_back(end);
    has_skip_.push_back(has_skip);
  }
}

// Iterate reads_cache_ and return reads that overlap the range. In order to
// avoid copying Read protos raw pointers are returned. Since all the reads
// are allocated in Python we don't need to worry about the memory management.
std::vector<const nucleus::ReadStruct*> InMemoryReader::Query(
    const Range& range) const {
  std::vector<const nucleus::ReadStruct*> out;
  for (size_t i = 0; i < reads_cache_.size(); ++i) {
    const auto* read = reads_cache_[i];
    int64_t start = read->alignment.position.position;
    int64_t end = read_ends_[i];
    if (read->alignment.position.reference_name == range.reference_name &&
        start < range.end && end > range.start &&
        (!has_skip_[i] || ReadNonSkipOverlapLen(*read, range) > 0)) {
      out.emplace_back(read);
    }
  }
  return out;
}

// Implementation of VariantLabel. This functionality is moved from
// variant_labeler.py.
int VariantLabel::LabelForAltAlleles(
    const absl::flat_hash_set<int>& alt_indices_set) const {
  int label_value = 0;

  for (int i = 0; i < genotype.size(); i++) {
    if (genotype[i] == 0) {
      continue;
    }
    if (alt_indices_set.contains(genotype[i] - 1)) {
      label_value++;
    }
  }
  CHECK(label_value >= 0 && label_value <= 2);
  return label_value;
}

absl::string_view CustomizedClassesLabel::GetClassStatus(
    const ::google::protobuf::Map<std::string, ::nucleus::genomics::v1::ListValue>&
        info_field) const {
  if (info_field.find(info_field_name) == info_field.end()) {
    LOG(FATAL) << "Cannot create class labels: VCF file does not contain INFO/"
               << info_field_name << " field";
  }

  absl::string_view class_status =
      info_field.at(info_field_name).values(0).string_value();

  if (classes_dict.find(std::string(class_status)) == classes_dict.end()) {
    std::stringstream all_classes;
    for (const auto& [class_status, label] : classes_dict) {
      all_classes << class_status << ", ";
    }
    LOG(FATAL) << "class_status status unknown: " << class_status
               << " Known status: " << all_classes.str();
  }
  return class_status;
}

namespace {
// Represents a variant allele with common prefixes and suffixes trimmed.
struct StrippedVariant {
  int64_t start;
  std::string ref;
  std::string alt;
};

// Strips common trailing (suffix) and leading (prefix) bases between REF and
// ALT, adjusting the 0-based genomic start position accordingly.
//
// This ensures representation parity between candidate alleles generated during
// pileup/assembly (which may include anchor context or extra padding) and truth
// VCF alleles (which may be parsimoniously represented).
StrippedVariant StripVariantAffixes(int64_t pos, absl::string_view ref_sv,
                                    absl::string_view alt_sv) {
  int64_t new_pos = pos;
  std::string ref(ref_sv);
  std::string alt(alt_sv);

  // 1. Strip matching suffix bases from right to left while length > 1.
  while (ref.length() > 1 && alt.length() > 1 && ref.back() == alt.back()) {
    ref.pop_back();
    alt.pop_back();
  }

  // 2. Strip matching prefix bases from left to right while length > 1,
  // incrementing the genomic coordinate.
  while (ref.length() > 1 && alt.length() > 1 && ref.front() == alt.front()) {
    ref.erase(0, 1);
    alt.erase(0, 1);
    new_pos++;
  }

  return {new_pos, ref, alt};
}
}  // namespace

// This function determines the integer classification label (e.g., 0=ref,
// 1=germline, 2=somatic) for a candidate variant based on its alternate
// alleles.
//
// NOTE: This logic is used specifically for DeepSomatic (somatic variant
// calling). Standard germline DeepVariant uses VariantLabel::LabelForAltAlleles
// (calculating diploid 0/0, 0/1, 1/1 genotypes) and is completely unaffected.
//
// 1. Multi-truth support: Evaluates all truth variants overlapping this locus
//    (`truth_variants`), avoiding false negatives when multiple somatic or
//    germline variants occur at the same start position.
// 2. Affix stripping: Strips common prefixes/suffixes from both candidate and
//    truth alleles to achieve robust representation matching regardless of
//    VCF padding differences.
// 3. Status lookup: For matching stripped alleles, extracts the class status
//    string from the truth variant's INFO field (e.g. INFO/type="somatic") and
//    looks up its integer value in `classes_dict`.
// 4. Max label aggregation: Takes the maximum label across all matching
//    alleles (in DeepSomatic, prioritizing somatic (2) over germline (1) or
//    ref (0) based on the `--customized_classes_labeler_classes_list` order).
int CustomizedClassesLabel::LabelForAltAlleles(
    const absl::flat_hash_set<int>& alt_indices_set) const {
  // If no truth variants overlap this position, assign reference label (0).
  if (truth_variants.empty() && truth_variant.reference_name().empty()) {
    return 0;
  }

  // Use the full list of overlapping truth variants if populated, otherwise
  // fall back to the single truth_variant proto.
  const auto& truth_list =
      !truth_variants.empty()
          ? truth_variants
          : std::vector<nucleus::genomics::v1::Variant>{truth_variant};

  int label_value = 0;

  // Iterate over all candidate alternate allele indices being evaluated.
  for (int ind : alt_indices_set) {
    if (ind < 0 || ind >= variant.alternate_bases_size()) continue;

    // Strip candidate allele against candidate reference.
    StrippedVariant cand =
        StripVariantAffixes(variant.start(), variant.reference_bases(),
                            variant.alternate_bases(ind));

    // Compare against all overlapping truth variants.
    for (const auto& truth_var : truth_list) {
      // Skip homozygous reference truth records (0/0).
      if (!truth_var.calls().empty() &&
          truth_var.calls(0).genotype_size() >= 2 &&
          truth_var.calls(0).genotype(0) == 0 &&
          truth_var.calls(0).genotype(1) == 0) {
        continue;
      }

      // Check each alternate allele within the truth variant.
      for (int t_idx = 0; t_idx < truth_var.alternate_bases_size(); ++t_idx) {
        StrippedVariant t_var =
            StripVariantAffixes(truth_var.start(), truth_var.reference_bases(),
                                truth_var.alternate_bases(t_idx));

        // Exact match on stripped start coordinate, REF, and ALT allele.
        if (cand.start == t_var.start && cand.ref == t_var.ref &&
            cand.alt == t_var.alt) {
          absl::string_view true_class_status =
              GetClassStatus(truth_var.info());
          auto it = classes_dict.find(std::string(true_class_status));
          if (it != classes_dict.end()) {
            int cand_label = it->second;
            // Retain the highest priority label (e.g. somatic > germline).
            if (cand_label > label_value) {
              label_value = cand_label;
            }
          }
          break;
        }
      }
    }
  }

  return label_value;
}

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning
