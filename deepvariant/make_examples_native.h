/*
 * Copyright 2023 Google LLC.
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

#ifndef LEARNING_GENOMICS_DEEPVARIANT_MAKE_EXAMPLES_NATIVE_H_
#define LEARNING_GENOMICS_DEEPVARIANT_MAKE_EXAMPLES_NATIVE_H_

#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "deepvariant/deep_variant_call_struct.h"
#include "deepvariant/pileup_image_native.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include "absl/container/flat_hash_map.h"
#include "absl/container/flat_hash_set.h"
#include "absl/log/log.h"
#include "absl/strings/string_view.h"
#include "absl/types/span.h"
#include "third_party/nucleus/io/example_writer.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/io/reference.h"
#include "third_party/nucleus/io/variant_struct.h"
#include "third_party/nucleus/protos/struct.pb.h"
#include "third_party/nucleus/protos/variants.pb.h"
#include "google/protobuf/map.h"
#include "tensorflow/core/example/example.pb.h"

namespace learning {
namespace genomics {
namespace deepvariant {

// This enum matches the Python enum in
// dv_utils.py
enum class EncodedVariantType {
  kUnknown = 0,
  kSnp = 1,
  kIndel = 2,
};

struct Sample {
  Sample() = default;
  explicit Sample(const SampleOptions& options) : sample_options(options){};

  SampleOptions sample_options;
  std::unique_ptr<nucleus::ExampleWriter> writer;

  bool needs_alt_alignment;
  absl::flat_hash_set<DeepVariantChannelEnum> channels_enum_to_blank;
  absl::flat_hash_set<EncodedVariantType> encoded_variant_types_to_blank;
};

// Cache of reads. Reads are passed from Python as ReadStruct pointers.
// InMemoryReader serves as a container of Read pointers passed from Python.
// Query returns a vector of pointers to avoid copying.
class InMemoryReader {
 public:
  explicit InMemoryReader(const std::vector<const nucleus::ReadStruct*>& reads);

  // Returns reads overlapping the range. A spliced read that crosses the range
  // only through a CigarOpType::SKIP (N) intron is not returned.
  std::vector<const nucleus::ReadStruct*> Query(
      const nucleus::RangeStruct& range) const;

 private:
  const std::vector<const nucleus::ReadStruct*>& reads_cache_;
  std::vector<int64_t> read_ends_;
  // Whether each read has a CigarOpType::SKIP op. Reads without one skip the
  // CIGAR walk in Query.
  std::vector<bool> has_skip_;
};

// VariantLabel data structure is exposed to Python. It represents a training
// example label. It implements a virtual method that calculates a training
// label value for a given set of alt allele indices.
struct VariantLabel {
  VariantLabel() = default;
  explicit VariantLabel(bool is_confident,
                        const nucleus::genomics::v1::Variant& variant,
                        const std::vector<int>& genotype, bool is_denovo)
      : is_confident(is_confident),
        variant(variant),
        genotype(genotype),
        is_denovo(is_denovo) {}

  virtual ~VariantLabel() = default;
  virtual int LabelForAltAlleles(
      const absl::flat_hash_set<int>& alt_indices_set) const;
  bool is_confident;

  nucleus::genomics::v1::Variant variant;
  std::vector<int> genotype;
  bool is_denovo;
};

// Returns true if the labeler set the FALLBACK_LABELED info field on `variant`.
bool IsFallbackLabeled(const nucleus::genomics::v1::Variant& variant);

// CustomizedClassesLabel data structure is exposed to Python. It represents
// a training example label created with CustomClassesLabeler. It implements
// a virtual method that calculates a training label value for a given set
// of alt allele indices.
// Following members are derived from VariantLabel.
//  bool is_confident;
//  nucleus::genomics::v1::Variant variant;

// CustomizedClassesLabel handles multi-class classification labels.
//
// NOTE: This labeler is used specifically for DeepSomatic (somatic variant
// calling), where `--labeler_algorithm=customized_classes_labeler` and
// `--customized_classes_labeler_classes_list="ref,germline,somatic"`. Standard
// germline DeepVariant uses HaplotypeVariantLabeler / VariantLabel (diploid
// 0/0, 0/1, 1/1) and is completely unaffected by this class.
struct CustomizedClassesLabel : public VariantLabel {
  CustomizedClassesLabel() = default;
  explicit CustomizedClassesLabel(
      bool is_confident_p, const nucleus::genomics::v1::Variant& variant_p,
      const nucleus::genomics::v1::Variant& truth_variant_p,
      const std::unordered_map<std::string, int>& classes_dict,
      const std::string& info_field_name)
      : VariantLabel(is_confident_p, variant_p, {}, false),
        truth_variant(truth_variant_p),
        truth_variants({truth_variant_p}),
        classes_dict(classes_dict),
        info_field_name(info_field_name) {}
  explicit CustomizedClassesLabel(
      bool is_confident_p, const nucleus::genomics::v1::Variant& variant_p,
      const std::vector<nucleus::genomics::v1::Variant>& truth_variants_p,
      const std::unordered_map<std::string, int>& classes_dict,
      const std::string& info_field_name)
      : VariantLabel(is_confident_p, variant_p, {}, false),
        truth_variant(truth_variants_p.empty()
                          ? nucleus::genomics::v1::Variant()
                          : truth_variants_p[0]),
        truth_variants(truth_variants_p),
        classes_dict(classes_dict),
        info_field_name(info_field_name) {}
  ~CustomizedClassesLabel() override = default;

  // Computes the integer label for the evaluated candidate alternate alleles.
  // In DeepSomatic (classes="ref,germline,somatic"), if candidate alleles match
  // multiple overlapping truth records, priority follows list order (somatic: 2
  // > germline: 1 > ref: 0) by taking the maximum matching label.
  int LabelForAltAlleles(
      const absl::flat_hash_set<int>& alt_indices_set) const override;
  absl::string_view GetClassStatus(
      const ::google::protobuf::Map<std::string, ::nucleus::genomics::v1::ListValue>&
          info_field) const;

  nucleus::genomics::v1::Variant truth_variant;
  std::vector<nucleus::genomics::v1::Variant> truth_variants;
  std::unordered_map<std::string, int> classes_dict;
  std::string info_field_name;
};

// Generates TensorFlow examples from candidates and reads.
class ExamplesGenerator {
 public:
  // Reads realigned to each alt haplotype, keyed by alt allele.
  using RealignedReadsByAlt =
      absl::flat_hash_map<std::string, std::vector<nucleus::ReadStruct>>;

  explicit ExamplesGenerator(
      const MakeExamplesOptions& options,
      const std::unordered_map<std::string, std::string>& example_filenames,
      bool test_mode = false);

  ~ExamplesGenerator();

  // Encodes candidates into TensorFlow examples containing pileup images
  // and writes them to TFRecord.
  MakeExamplesStats WriteExamplesInRegion(
      absl::Span<const DeepVariantCallStruct* const> candidates,
      absl::Span<const std::vector<const nucleus::ReadStruct*>>
          reads_per_sample,
      absl::Span<const int> sample_order,
      // std::string has to be used here instead of absl::string view due to the
      // Python binding restrictions.
      const std::string& role,
      // const std::vector<VariantLabel>& labels,
      absl::Span<const float> mean_coverage_per_sample,
      std::vector<int>* image_shape);

  void AppendLabel(std::unique_ptr<VariantLabel> label) {
    labels_.push_back(std::move(label));
  }

  void SignalShardFinished() {}

 private:
  friend class ExamplesGeneratorPeer;

  // Generates all pairs of alt alleles and ref.
  std::vector<std::vector<std::string>> AltAlleleCombinations(
      const DeepVariantCallStruct& candidate) const;

  // Generates only the specified pairs of alt alleles.
  std::vector<std::vector<std::string>> AltAlleleCombinationsFromIndices(
      const DeepVariantCallStruct& candidate) const;

  // Creates haplotype by concatenating alt bases and reference from both sides.
  // Haplotype length should be equal pileup image width.
  // ref_start_out and ref_end_out are haplotype's start and end in reference
  // coordinates.
  std::string CreateHaplotype(const nucleus::VariantStruct& variant,
                              absl::string_view alt, int64_t* ref_start_out,
                              int64_t* ref_end_out) const;

  // Encodes a variant into a pileup example.
  std::string EncodeExample(
      std::vector<std::vector<std::unique_ptr<ImageRow>>>& image_per_sample,
      std::vector<std::vector<std::vector<std::unique_ptr<ImageRow>>>>&
          alt_image_per_sample,
      const nucleus::VariantStruct& variant, const std::string& encoded_variant,
      absl::Span<const std::string> alt_combination, MakeExamplesStats& stats,
      std::vector<int>& image_shape,
      const std::unique_ptr<VariantLabel>& label) const;

  // Encodes a variant into an example with empty image data.
  // Used when skip_image_data_for_oracle_analysis is set to skip pileup
  // image generation.
  std::string EncodeExampleWithoutImage(
      const nucleus::VariantStruct& variant, const std::string& encoded_variant,
      absl::Span<const std::string> alt_combination, MakeExamplesStats& stats,
      std::vector<int>& image_shape,
      const std::unique_ptr<VariantLabel>& label) const;

  // Populates shared metadata fields (locus, variant/encoded, variant_type,
  // alt_allele_indices, sequencing_type, label, denovo_label) into a
  // tf.Example. Used by both EncodeExample and EncodeExampleWithoutImage.
  // `encoded_variant` is the serialized Variant proto for `variant/encoded`.
  void PopulateExampleMetadata(
      tensorflow::Example& example, const nucleus::VariantStruct& variant,
      const std::string& encoded_variant,
      absl::Span<const std::string> alt_combination, MakeExamplesStats& stats,
      const std::unique_ptr<VariantLabel>& label) const;

  // Generates one or more examples from a given candidate. Example(s) are
  // written to TFRecord.
  void CreateAndWriteExamplesForCandidate(
      const DeepVariantCallStruct& candidate, const Sample& sample,
      absl::Span<const int> sample_order,
      absl::Span<const InMemoryReader> readers, MakeExamplesStats& stats,
      std::vector<int>& image_shape,
      absl::Span<const float> mean_coverage_per_sample,
      const std::unique_ptr<VariantLabel>& label);

  // Builds the alt-aligned pileup images of `alt_combination` into
  // `alt_images`. `realigned_reads_cache` is filled on first use and reused
  // across the alt combinations of one candidate, so each alt haplotype is
  // realigned to only once per candidate and sample.
  void CreateAltAlignedImages(
      const DeepVariantCallStruct& candidate,
      const std::vector<std::string>& alt_combination,
      absl::Span<const nucleus::ReadStruct> trimmed_reads, int sample_order,
      const nucleus::RangeStruct& region,
      std::vector<std::vector<std::unique_ptr<ImageRow>>>& alt_images,
      float mean_coverage, RealignedReadsByAlt& realigned_reads_cache,
      std::vector<int64_t>* original_start_positions = nullptr);

  // Returns true if the variant needs alt alignment.
  bool NeedAltAlignment(const nucleus::VariantStruct& variant) const;

  // Returns true if the sample needs alt alignment.
  bool SampleNeedsAltAlignment(const SampleOptions& sample_options) const;

  // Helper methods to extract reference bases for a given range.
  // For candidates on either edge of the contig, GetReferenceBasesForPileup
  // will pad the reference bases with Ns to ensure that the reference bases
  // span the width of the pileup image.
  std::string GetReferenceBasesForPileup(
      const nucleus::VariantStruct& variant) const;
  std::string GetReferenceBases(const nucleus::RangeStruct& region) const;
  // Make examples config.
  const MakeExamplesOptions options_;

  std::unique_ptr<nucleus::GenomeReference> ref_reader_;

  // Half width of pileup image.
  int half_width_;

  // PileupImageEncoderNative instance.
  PileupImageEncoderNative pileup_image_;

  // Samples keyed by role.
  absl::flat_hash_map<std::string, Sample> samples_;

  // Alt aligned pileup option.
  AltAlignedPileup alt_aligned_pileup_;

  // Total height of the pileup image.
  int pileup_image_height_;

  std::vector<std::unique_ptr<VariantLabel>> labels_;
};

// Helper class to allow unit testing of some private methods.
class ExamplesGeneratorPeer {
 public:
  // Calls private AltAlleleCombinations.
  static std::vector<std::vector<std::string>> CallAltAlleleCombinations(
      const ExamplesGenerator& generator,
      const DeepVariantCallStruct& candidate) {
    return generator.AltAlleleCombinations(candidate);
  }

  static std::vector<std::vector<std::string>> CallAltAlleleCombinations(
      const ExamplesGenerator& generator, const DeepVariantCall& candidate) {
    return generator.AltAlleleCombinations(
        DeepVariantCallStruct::FromProto(candidate));
  }

  static std::string CallCreateHaplotype(const ExamplesGenerator& generator,
                                         const nucleus::VariantStruct& variant,
                                         absl::string_view alt,
                                         int64_t* ref_start_out,
                                         int64_t* ref_end_out) {
    return generator.CreateHaplotype(variant, alt, ref_start_out, ref_end_out);
  }

  static std::string CallCreateHaplotype(
      const ExamplesGenerator& generator,
      const nucleus::genomics::v1::Variant& variant, absl::string_view alt,
      int64_t* ref_start_out, int64_t* ref_end_out) {
    return generator.CreateHaplotype(nucleus::VariantStruct::FromProto(variant),
                                     alt, ref_start_out, ref_end_out);
  }

  static void SetRefReader(
      ExamplesGenerator& generator,
      std::unique_ptr<nucleus::GenomeReference> ref_reader) {
    generator.ref_reader_ = std::move(ref_reader);
  }

  static bool NeedAltAlignment(const ExamplesGenerator& generator,
                               const nucleus::VariantStruct& variant) {
    return generator.NeedAltAlignment(variant);
  }

  static bool NeedAltAlignment(const ExamplesGenerator& generator,
                               const nucleus::genomics::v1::Variant& variant) {
    return generator.NeedAltAlignment(
        nucleus::VariantStruct::FromProto(variant));
  }

  static std::string CallGetReferenceBasesForPileup(
      const ExamplesGenerator& generator,
      const nucleus::VariantStruct& variant) {
    return generator.GetReferenceBasesForPileup(variant);
  }

  static std::string CallGetReferenceBasesForPileup(
      const ExamplesGenerator& generator,
      const nucleus::genomics::v1::Variant& variant) {
    return generator.GetReferenceBasesForPileup(
        nucleus::VariantStruct::FromProto(variant));
  }

  static void CallCreateAltAlignedImages(
      ExamplesGenerator& generator, const DeepVariantCall& candidate,
      const std::vector<std::string>& alt_combination,
      absl::Span<const nucleus::ReadStruct> trimmed_reads, int sample_order,
      const nucleus::RangeStruct& region,
      std::vector<std::vector<std::unique_ptr<ImageRow>>>& alt_images,
      float mean_coverage,
      ExamplesGenerator::RealignedReadsByAlt& realigned_reads_cache,
      std::vector<int64_t>* original_start_positions) {
    generator.CreateAltAlignedImages(
        DeepVariantCallStruct::FromProto(candidate), alt_combination,
        trimmed_reads, sample_order, region, alt_images, mean_coverage,
        realigned_reads_cache, original_start_positions);
  }
};

std::string GetExamplesFilename(const MakeExamplesOptions& options,
                                const Sample& sample, bool add_suffix = false);

// Returns the number of reference bases of `read` that fall inside `region`,
// not counting CigarOpType::SKIP (N) introns. Returns 0 if `read` is on a
// different contig.
int64_t ReadNonSkipOverlapLen(const nucleus::ReadStruct& read,
                              const nucleus::RangeStruct& region);

}  // namespace deepvariant
}  // namespace genomics
}  // namespace learning

#endif  // LEARNING_GENOMICS_DEEPVARIANT_MAKE_EXAMPLES_NATIVE_H_
