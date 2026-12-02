/*
 * Copyright 2018 Google LLC.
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

// Implementation of sam_reader.h
#include "third_party/nucleus/io/sam_reader.h"

#include <errno.h>
#include <stdint.h>

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "absl/log/log.h"
#include "absl/strings/match.h"
#include "absl/strings/numbers.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/str_split.h"
#include "absl/strings/string_view.h"
#include "absl/strings/strip.h"
#include "htslib/cram.h"
#include "htslib/hts.h"
#include "htslib/hts_endian.h"
#include "htslib/sam.h"
#include "third_party/nucleus/core/status.h"
#include "third_party/nucleus/core/statusor.h"
#include "third_party/nucleus/io/hts_path.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/io/sam_utils.h"
#include "third_party/nucleus/platform/types.h"
#include "third_party/nucleus/protos/cigar.pb.h"
#include "third_party/nucleus/protos/position.pb.h"
#include "third_party/nucleus/protos/range.pb.h"
#include "third_party/nucleus/protos/reads.pb.h"
#include "third_party/nucleus/util/utils.h"
#include "google/protobuf/repeated_field.h"
#include "re2/re2.h"

namespace nucleus {

using absl::string_view;
using nucleus::ReadStruct;
using nucleus::genomics::v1::CigarUnit;
using nucleus::genomics::v1::Position;
using nucleus::genomics::v1::Range;
using nucleus::genomics::v1::Read;
using nucleus::genomics::v1::SamHeader;
using nucleus::genomics::v1::SamReaderOptions;
using std::vector;

using google::protobuf::RepeatedField;

namespace {

inline constexpr char kOQ[] = "OQ";

bool FileTypeIsIndexable(htsFormat format) {
  return format.format == bam || format.format == cram;
}

void AddHeaderLineToHeader(const string& line, SamHeader& header) {
  int tagLen = 3;

  static const std::map<string, nucleus::genomics::v1::SamHeader_SortingOrder>
      sorting_order_map = {{"coordinate", SamHeader::COORDINATE},
                           {"queryname", SamHeader::QUERYNAME},
                           {"unknown", SamHeader::UNKNOWN},
                           {"unsorted", SamHeader::UNSORTED}};

  static const std::map<string,
                        nucleus::genomics::v1::SamHeader_AlignmentGrouping>
      alignment_grouping_map = {{"none", SamHeader::NONE},
                                {"query", SamHeader::QUERY},
                                {"reference", SamHeader::REFERENCE}};

  for (const string_view& token : absl::StrSplit(line, '\t')) {
    if (token == kSamHeaderTag) continue;
    // TODO: remove string conversions.
    const string tag = string(token.substr(0, tagLen));
    const string value = string(token.substr(tagLen));
    if (tag == kVNTag) {
      header.set_format_version(value);
    } else if (tag == kSOTag) {
      const auto& it = sorting_order_map.find(value);
      if (it == sorting_order_map.end()) {
        LOG(WARNING) << "Unknown sorting order, defaulting to unknown: "
                     << line;
        header.set_sorting_order(SamHeader::UNKNOWN);
      } else {
        header.set_sorting_order(it->second);
      }
    } else if (tag == kGOTag) {
      const auto& it = alignment_grouping_map.find(value);
      if (it == alignment_grouping_map.end()) {
        LOG(WARNING) << "Unknown alignment grouping, defaulting to none: "
                     << line;
        header.set_alignment_grouping(SamHeader::NONE);
      } else {
        header.set_alignment_grouping(it->second);
      }
    } else if (tag == kSamHeaderTag) {
      // Skip this since it's the header line token.
    } else if (tag == kpbTag) {
      // Skip this since it is a PacBio Header Tag.
    } else {
      LOG(WARNING) << "Unknown tag " << tag
                   << " in header line, ignoring: " << line;
    }
  }
}

void AddReadGroupToHeader(const string& line,
                          nucleus::genomics::v1::ReadGroup* readgroup) {
  int tagLen = 3;
  for (const string_view token : absl::StrSplit(line, '\t')) {
    if (token == kSamReadGroupTag) continue;
    // TODO: remove string conversions.
    const string tag = string(token.substr(0, tagLen));
    const string value = string(token.substr(tagLen));
    if (tag == kIDTag) {
      readgroup->set_name(value);
    } else if (tag == kCNTag) {
      readgroup->set_sequencing_center(value);
    } else if (tag == kDSTag) {
      readgroup->set_description(value);
    } else if (tag == kDTTag) {
      readgroup->set_date(value);
    } else if (tag == kFOTag) {
      readgroup->set_flow_order(value);
    } else if (tag == kKSTag) {
      readgroup->set_key_sequence(value);
    } else if (tag == kLBTag) {
      readgroup->set_library_id(value);
    } else if (tag == kPGTag) {
      readgroup->add_program_ids(value);
    } else if (tag == kPITag) {
      int size;
      CHECK(absl::SimpleAtoi(value, &size));
      readgroup->set_predicted_insert_size(size);
    } else if (tag == kPLTag) {
      readgroup->set_platform(value);
    } else if (tag == kPMTag) {
      readgroup->set_platform_model(value);
    } else if (tag == kPUTag) {
      readgroup->set_platform_unit(value);
    } else if (tag == kSMTag) {
      readgroup->set_sample_id(value);
    } else if (tag == kBCTag || tag == kCMTag) {
      // Known flags that we don't need to do anything on.
      continue;
    } else {
      LOG(WARNING) << "Unknown tag " << tag
                   << " in RG line, ignoring: " << line;
    }
  }
}

void AddProgramToHeader(const string& line,
                        nucleus::genomics::v1::Program* program) {
  int tagLen = 3;
  for (const string_view token : absl::StrSplit(line, '\t')) {
    if (token == kSamProgramTag) continue;
    // TODO: remove string conversions.
    const string tag = string(token.substr(0, tagLen));
    const string value = string(token.substr(tagLen));
    if (tag == kIDTag) {
      program->set_id(value);
    } else if (tag == kPNTag) {
      program->set_name(value);
    } else if (tag == kCLTag) {
      program->set_command_line(value);
    } else if (tag == kPPTag) {
      program->set_prev_program_id(value);
    } else if (tag == kDSTag) {
      program->set_description(value);
    } else if (tag == kVNTag) {
      program->set_version(value);
    }
  }
}

// This function is only checking the Read fields that has been filled.
// If you're modifying this function, please make sure any fields here have
// been previously filled.
bool PartialReadSatisfiesRequirements(
    const nucleus::ReadStruct& read,
    const nucleus::genomics::v1::ReadRequirements& requirements) {
  return (requirements.keep_duplicates() || !read.duplicate_fragment) &&
         (requirements.keep_failed_vendor_quality_checks() ||
          !read.failed_vendor_quality_checks) &&
         (requirements.keep_secondary_alignments() ||
          !read.secondary_alignment) &&
         (requirements.keep_supplementary_alignments() ||
          !read.supplementary_alignment);
}

bool IsReadProperlyPlaced(const nucleus::ReadStruct& read) {
  return (read.number_reads < 2 || read.proper_placement ||
          !read.has_next_mate_position ||
          read.next_mate_position.reference_name.empty() ||
          !read.has_alignment ||
          read.alignment.position.reference_name ==
              read.next_mate_position.reference_name);
}

nucleus::genomics::v1::SamHeader ParseSamHeader(const bam_hdr_t* header) {
  nucleus::genomics::v1::SamHeader sam_header;
  if (header == nullptr) return sam_header;

  if (header->text != nullptr) {
    const std::vector<string> header_lines_split =
        absl::StrSplit(header->text, '\n');

    for (const string& header_line : header_lines_split) {
      if (header_line.length() < 3) continue;
      const string& header_tag = header_line.substr(0, 3);
      if (header_tag == kSamHeaderTag) {
        AddHeaderLineToHeader(header_line, sam_header);
      } else if (header_tag == kSamReferenceSequenceTag) {
        // We parse contigs separately below since they are structured by SAM
        // already.
      } else if (header_tag == kSamReadGroupTag) {
        AddReadGroupToHeader(header_line,
                             sam_header.mutable_read_groups()->Add());
      } else if (header_tag == kSamProgramTag) {
        AddProgramToHeader(header_line, sam_header.mutable_programs()->Add());
      } else if (header_tag == kSamCommentTag) {
        // Start at pos 4 to exclude the tab character after the tag.
        sam_header.add_comments(header_line.length() > 4 ? header_line.substr(4) : "");
      } else if (header_tag.empty()) {
        // Allow blank header lines
      } else {
        LOG(WARNING) << "Unrecognized SAM header type, ignoring: " << header_line;
      }
    }
  }
  for (int i = 0; i < header->n_targets; ++i) {
    nucleus::genomics::v1::ContigInfo* contig =
        sam_header.mutable_contigs()->Add();
    contig->set_name(header->target_name[i]);
    contig->set_n_bases(header->target_len[i]);
    contig->set_pos_in_fasta(i);
  }
  return sam_header;
}

// Checks all ReadRequirements directly from the raw htslib bam1_t record,
// avoiding the expensive ConvertToPb conversion. This function replicates the
// combined logic of PartialReadSatisfiesRequirements (duplicate, QC fail,
// secondary, supplementary checks) and the full ReadSatisfiesRequirements
// (alignment, proper placement, mapping quality checks) but operates on the
// bam1_core_t flags and fields instead of converting to ReadStruct.
//
// Parameters:
//   b: Raw htslib BAM record containing core flags, tid, mtid, etc.
//   requirements: The ReadRequirements proto specifying which reads to keep.
//
// Returns true if the raw read satisfies all requirements.
bool RawReadSatisfiesRequirements(
    const bam1_t* b,
    const nucleus::genomics::v1::ReadRequirements& requirements) {
  const bam1_core_t* c = &b->core;

  // Partial requirements: duplicate, vendor QC fail, secondary, supplementary.
  if (!requirements.keep_duplicates() && (c->flag & BAM_FDUP)) return false;
  if (!requirements.keep_failed_vendor_quality_checks() &&
      (c->flag & BAM_FQCFAIL))
    return false;
  if (!requirements.keep_secondary_alignments() && (c->flag & BAM_FSECONDARY))
    return false;
  if (!requirements.keep_supplementary_alignments() &&
      (c->flag & BAM_FSUPPLEMENTARY))
    return false;

  // Full requirements: alignment status.
  bool is_mapped = !(c->flag & BAM_FUNMAP);
  if (!requirements.keep_unaligned() && !is_mapped) return false;

  // Mapping quality check (only for mapped reads).
  if (is_mapped && c->qual < requirements.min_mapping_quality()) return false;

  // Proper placement check.
  if (!requirements.keep_improperly_placed()) {
    bool paired = c->flag & BAM_FPAIRED;
    int number_reads = paired ? 2 : 1;
    bool proper_placement = c->flag & BAM_FPROPER_PAIR;
    bool mate_is_mapped = paired && !(c->flag & BAM_FMUNMAP) && c->mtid >= 0;

    // Mirror IsReadProperlyPlaced logic on raw fields.
    bool is_properly_placed =
        (number_reads < 2 || proper_placement || !mate_is_mapped ||
         !is_mapped || (c->tid >= 0 && c->tid == c->mtid));
    if (!is_properly_placed) return false;
  }

  return true;
}
}  // namespace

namespace sam_reader_internal {

// Validates that a BAM record's tid and mtid fall within [-1, h->n_targets)
// and have non-null target_name entries when >= 0. htslib's sam_read1_bam only
// checks tid and mtid when passed a non-null header, and older htslib versions
// leave fp->bam_header null on BAM files during Query().
::nucleus::Status ValidateRecordContigIds(const bam_hdr_t* h, const bam1_t* b) {
  if (h == nullptr) {
    return ::nucleus::InvalidArgument("BAM header cannot be null");
  }
  if (b == nullptr) {
    return ::nucleus::InvalidArgument("BAM record cannot be null");
  }
  const bam1_core_t* c = &b->core;
  if (h->n_targets < 0 || c->tid < -1 || c->tid >= h->n_targets ||
      (c->tid >= 0 &&
       (h->target_name == nullptr || h->target_name[c->tid] == nullptr))) {
    return ::nucleus::DataLoss(absl::StrCat(
        "BAM record tid (", c->tid, ") out of range [-1, ", h->n_targets, ")"));
  }
  if (c->mtid < -1 || c->mtid >= h->n_targets ||
      (c->mtid >= 0 &&
       (h->target_name == nullptr || h->target_name[c->mtid] == nullptr))) {
    return ::nucleus::DataLoss(absl::StrCat("BAM record mtid (", c->mtid,
                                            ") out of range [-1, ",
                                            h->n_targets, ")"));
  }
  return ::nucleus::Status();
}

// Returns false if Read does not satisfy all of the ReadRequirements.
bool ReadSatisfiesRequirements(
    const nucleus::ReadStruct& read,
    const nucleus::genomics::v1::ReadRequirements& requirements) {
  return PartialReadSatisfiesRequirements(read, requirements) &&
         (requirements.keep_unaligned() || read.has_alignment) &&
         (requirements.keep_improperly_placed() ||
          IsReadProperlyPlaced(read)) &&
         (!read.has_alignment ||
          read.alignment.mapping_quality >= requirements.min_mapping_quality());
}

}  // namespace sam_reader_internal

// -----------------------------------------------------------------------------
//
// Reader for SAM/BAM/CRAM etc formats containing NGS reads supported by htslib.
//
// -----------------------------------------------------------------------------

// Returns true if query starts with the first prefix_len letters of prefix.
static inline bool StartsWith(const string& query, const char prefix[],
                              int prefix_len) {
  return query.compare(0, prefix_len, prefix) == 0;
}

// Parses out the aux tag attributes of a SAM record.
//
// From https://samtools.github.io/hts-specs/SAMv1.pdf
// 1.5 The alignment section: optional fields
//
// All optional fields follow the TAG:TYPE:VALUE format where TAG is a
// two-character string that matches /[A-Za-z][A-Za-z0-9]/. Each TAG can only
// appear once in one alignment line. A TAG containing lowercase letters are
// reserved for end users. In an optional field, TYPE is a single
// case-sensitive letter which defines the format of VALUE:
//
// Type Regexp matching VALUE Description
// A [!-~] Printable character
// i [-+]?[0-9]+ Signed integer
// f [-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)? Single-precision floating number
// Z [ !-~]* Printable string, including space
// H ([0-9A-F][0-9A-F])* Byte array in the Hex format
// B [cCsSiIf](,[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?)+ Integer or numeric
// array
//
// For an integer or numeric array (type ‘B’), the first letter indicates the
// type of numbers in the following comma separated array. The letter can be
// one of ‘cCsSiIf’, corresponding to int8 t (signed 8-bit integer), uint8 t
// (unsigned 8-bit integer), int16 t, uint16 t, int32 t, uint32 t and float,
// respectively.
//
// Args:
//   b: The htslib bam record we will parse aux fields from.
//   option: Controls how aux fields are parsed.
//   read_message: Destination for parsed aux fields.
//
// Returns:
//   tensorflow::Status. Will be ok() if parsing succeeded or was not required,
//   otherwise will contain an error_message describing the problem.
::nucleus::Status ParseAuxFields(const bam1_t* b,
                                 const SamReaderOptions& options,
                                 nucleus::ReadStruct* read_message) {
  if (options.aux_field_handling() != SamReaderOptions::PARSE_ALL_AUX_FIELDS) {
    return ::nucleus::Status();
  }
  const auto& aux_fields_to_keep = options.aux_fields_to_keep();

  uint8_t* s = bam_get_aux(b);
  const uint8_t* end = b->data + b->l_data;
  while (end - s >= 4) {
    // Each block is encoded like (each element is a byte):
    // [tag char 1, tag char 2, type byte, ...]
    // where the ... contents depends on the 2-character tag and type.
    const string tag = string(reinterpret_cast<char*>(s), 2);
    bool include_tag =
        (aux_fields_to_keep.empty() ||
         std::find(aux_fields_to_keep.begin(), aux_fields_to_keep.end(), tag) !=
             aux_fields_to_keep.end());
    s += 2;
    const uint8_t type = *s++;
    switch (type) {
      // An 'A' is just a single character string.
      case 'A': {
        if (include_tag) {
          // Safe since we know s is at least 4 bytes from the end.
          const string value = string(reinterpret_cast<char*>(s), 1);
          nucleus::SetReadStructInfoField(tag, value, read_message);
        }
        s += 1;
      } break;
      // These are all different byte-sized integers.
      case 'C':
      case 'c':
      case 'S':
      case 's':
      case 'I':
      case 'i': {
        const int size = nucleus::HtslibAuxSize(type);
        if (size < 0 || end - s < size)
          return ::nucleus::DataLoss("Malformed tag " + tag);
        errno = 0;
        const int value = bam_aux2i(s - 1);
        if (value == 0 && errno == EINVAL)
          return ::nucleus::DataLoss("Malformed tag " + tag);
        if (include_tag)
          nucleus::SetReadStructInfoField(tag, value, read_message);
        s += size;
      } break;
      // A 4-byte floating point.
      case 'f': {
        if (end - s < 4) return ::nucleus::DataLoss("Malformed tag " + tag);
        const float value = le_to_float(s);
        if (include_tag)
          nucleus::SetReadStructInfoField(tag, value, read_message);
        s += 4;
      } break;
      // Z and H are null-terminated strings.
      case 'Z':
      case 'H': {
        char* value = reinterpret_cast<char*>(s);
        for (; s < end && *s; ++s) {
        }  // Loop to the end.
        if (s >= end) return ::nucleus::DataLoss("Malformed tag " + tag);
        s++;
        // The H hex tag is not really used and likely deprecated (see:
        // https://sourceforge.net/p/samtools/mailman/message/28274509/
        // so we are explicitly skipping them here.
        if (type == 'Z' && include_tag)
          nucleus::SetReadStructInfoField(tag, value, read_message);
      } break;
      // B is an array of atomic types (strings, ints, floats).
      case 'B': {
        const uint8_t sub_type = *s++;
        const int element_size = HtslibAuxSize(sub_type);
        if (element_size < 0)
          return ::nucleus::DataLoss("invalid element_size for tag " + tag);
        // Prevents us from reading off the end of our buffer with le_to_u32.
        if (end - s < 4)
          return ::nucleus::DataLoss("data too short for tag " + tag);
        const int n_elements = le_to_u32(s);
        // We need to skip 4 bytes for n_elements int that occurs before the
        // array.
        s += 4;
        // Reject an element count that would walk past the end of the
        // record. Every scalar aux branch above already bounds-checks; the
        // 'B' array branch must too. Compute in 64-bit: n_elements is read as
        // a uint32 into an int, so a value >= 2^31 is itself negative.
        if (n_elements < 0 ||
            static_cast<int64_t>(n_elements) * element_size > (end - s)) {
          return ::nucleus::DataLoss("B-array length exceeds record for tag " +
                                     tag);
        }
        if (sub_type == 'c') {
          std::vector<int8_t> all_values;
          for (int i = 0; i < n_elements; i++) {
            if (include_tag) {
              int8_t value = le_to_i8(s);
              all_values.push_back(value);
            }
            s += element_size;
          }
          if (include_tag) {
            nucleus::SetReadStructInfoField(tag, all_values, read_message);
            nucleus::SetReadStructInfoFieldType(tag, sub_type, read_message);
          }
        } else if (sub_type == 'C') {
          std::vector<uint8_t> all_values;
          for (int i = 0; i < n_elements; i++) {
            if (include_tag) {
              uint8_t value = reinterpret_cast<uint8_t>(*s);
              all_values.push_back(value);
            }
            s += element_size;
          }
          if (include_tag && n_elements > 0) {
            nucleus::SetReadStructInfoField(tag, all_values, read_message);
            nucleus::SetReadStructInfoFieldType(tag, sub_type, read_message);
          }
        } else if (sub_type == 's') {
          std::vector<int16_t> all_values;
          for (int i = 0; i < n_elements; i++) {
            if (include_tag) {
              int16_t value = le_to_i16(s);
              all_values.push_back(value);
            }
            s += element_size;
          }
          if (include_tag) {
            nucleus::SetReadStructInfoField(tag, all_values, read_message);
            nucleus::SetReadStructInfoFieldType(tag, sub_type, read_message);
          }
        } else if (sub_type == 'S') {
          std::vector<uint16_t> all_values;
          for (int i = 0; i < n_elements; i++) {
            if (include_tag) {
              uint16_t value = le_to_u16(s);
              all_values.push_back(value);
            }
            s += element_size;
          }
          if (include_tag) {
            nucleus::SetReadStructInfoField(tag, all_values, read_message);
            nucleus::SetReadStructInfoFieldType(tag, sub_type, read_message);
          }
        } else if (sub_type == 'i') {
          std::vector<int32_t> all_values;
          for (int i = 0; i < n_elements; i++) {
            if (include_tag) {
              int32_t value = le_to_i32(s);
              all_values.push_back(value);
            }
            s += element_size;
          }
          if (include_tag) {
            nucleus::SetReadStructInfoField(tag, all_values, read_message);
            nucleus::SetReadStructInfoFieldType(tag, sub_type, read_message);
          }
        } else if (sub_type == 'I') {
          std::vector<uint32_t> all_values;
          for (int i = 0; i < n_elements; i++) {
            if (include_tag) {
              uint32_t value = le_to_u32(s);
              all_values.push_back(value);
            }
            s += element_size;
          }
          if (include_tag) {
            nucleus::SetReadStructInfoField(tag, all_values, read_message);
            nucleus::SetReadStructInfoFieldType(tag, sub_type, read_message);
          }
        } else if (sub_type == 'f') {
          std::vector<float> all_values;
          for (int i = 0; i < n_elements; i++) {
            if (include_tag) {
              float value = le_to_float(s);
              all_values.push_back(value);
            }
            s += element_size;
          }
          if (include_tag) {
            nucleus::SetReadStructInfoField(tag, all_values, read_message);
            nucleus::SetReadStructInfoFieldType(tag, sub_type, read_message);
          }
        } else {
          return ::nucleus::DataLoss("Unknown subtype " +
                                     std::to_string(sub_type));
        }
      } break;
      default: {
        return ::nucleus::DataLoss("Unknown tag " + tag);
      }
    }
  }

  // Everything parsed correctly, so we return OK.
  return ::nucleus::Status();
}

template <class T>
std::vector<T> AsVector(const google::protobuf::RepeatedPtrField<T>& container) {
  return std::vector<T>(container.begin(), container.end());
}

std::string GetReverseComplement(const std::string& sequence) {
  std::string complement;
  // Iterate through each character in the sequence
  for (char nucleotide : sequence) {
    // Convert the character to its complement
    switch (nucleotide) {
      case 'A':
        complement += 'T';
        break;
      case 'T':
        complement += 'A';
        break;
      case 'C':
        complement += 'G';
        break;
      case 'G':
        complement += 'C';
        break;
      default:
        // If the character is not a valid nucleotide, add it unchanged
        complement += nucleotide;
        break;
    }
  }
  // Reverse the complement string
  std::reverse(complement.begin(), complement.end());

  return complement;
}

// Parsing base modification strings.
constexpr LazyRE2 kBaseModificationRegexp = {
    R"(([ACGTUN])([-+])([a-z]+|[0-9]+)([.?]?))"};

std::map<string, string> ParseBaseModifications(
    const nucleus::ReadStruct& read) {
  /*
  Parse MM (base modifications) and ML (modification probabilities) AUX tags
  and construct a map of base modification values.

  This function currently only supports 5mC methylation. However, it should
  be easily modifiable to support other types of base modifications.

  See the SAM Optional Fields Specification for full details:
  https://samtools.github.io/hts-specs/SAMtags.pdf

  The MM tag is encoded as a string and specifies a list of modifications and
  their positions. Modifications are delimited by semicolons. Note that a more
  complex format that combines modifications is also available,
  but not supported here.

  Example MM tag:

  MM:Z:C+m?,2,3,4;A+a.,1,2,3;

  The first element specifies the base (C), strand (+),
  type of modification (m=5mC methylation), and
  how unspecified bases are handled:

    (? = no information; '.' = low prob; '' = low prob).

  The base modification specifier is followed by a comma-separated list of
  values corresponding to the 0-based nth occurrence of a base.

  2 --> The 3rd C in the sequence.
  3 --> 4 C's later (The 7th C)
  4 --> 5 C's later (The 12th C)

  The ML tag specifies the probability of each modification as an integer from
  0 to 255 inclusive. All values for each set of modifications are concatenated
  together. Continuing from the example above:

  ML:B:C,1,1,1,2,2,2

  In the above example: the 1's correspond to probabilities for
    1's correspond to probabilities for 5mC methylation (C+m?).
    2's correspond to probabilities for 6mA (A+a.).

  */
  std::map<string, string> result = {};

  if (read.info.count("MM") == 0 || read.info.count("ML") == 0 ||
      read.info.at("MM").size() == 0) {
    return result;
  }

  // The MN tag specifies the length of the sequence at the time MN/ML
  // were produced. If its value differs from the current sequence length,
  // then hard-clipping was performed and we cannot reliably
  // use base modification information.
  int32_t mn_size;
  if (read.info.count("MN") > 0) {
    mn_size = read.info.at("MN")[0].int_value;
  } else {
    mn_size = read.aligned_sequence.size();
  }

  if (mn_size != read.aligned_sequence.size()) {
    LOG_FIRST_N(WARNING, 1) << "MN tag does not match sequence length. "
                               "base-modification information will be "
                               "ignored.";
    return result;
  }

  string seq;
  if (read.alignment.position.reverse_strand) {
    seq = GetReverseComplement(read.aligned_sequence);
  } else {
    seq = read.aligned_sequence;
  }

  auto ml_values = read.info.at("ML");

  const auto mm_base_mods = absl::StrSplit(
      absl::StripSuffix(read.info.at("MM")[0].string_value, ";"), ';');

  // Wheras MM tag separates base modifications with a semicolon, the ML tag
  // concatenates the probabilities for each modification.
  int ml_offset = 0;

  string modification_spec;
  std::vector<uint8_t> base_modifications =
      std::vector<uint8_t>(read.aligned_sequence.size(), 0);

  for (const auto& mm_base_mod : mm_base_mods) {
    int mm_split_idx = 0;
    std::vector<string> mm_base_mod_split = absl::StrSplit(mm_base_mod, ',');
    // Continue if no bases are modified.
    if (mm_base_mod_split.size() <= 1) continue;

    // Check for valid base modification.
    // Currently we only support 5mC methylation.
    const int num_captures = 5;
    std::vector<absl::string_view> captures(num_captures);
    kBaseModificationRegexp->Match(
        mm_base_mod_split[0], 0, mm_base_mod_split[0].size(),
        RE2::Anchor::ANCHOR_BOTH, captures.data(), num_captures);
    char base = captures.at(1)[0];
    char strand = captures.at(2)[0];
    absl::string_view modification = captures.at(3);

    string modification_spec;
    if (base == 'C' && strand == '+' && modification == "m") {
      modification_spec = nucleus::k5mC;
    } else if (base == 'A' && strand == '+' && modification == "a") {
      modification_spec = nucleus::k6mA;
    } else if (base == 'T' && strand == '-' && modification == "a") {
      modification_spec = nucleus::k6mA;
    } else {
      // Currently only 5mC and 6mA methylation is supported.
      // Subtract 1 to account for base specification.
      ml_offset += mm_base_mod_split.size() - 1;
      continue;
    }

    base_modifications =
        std::vector<unsigned char>(read.aligned_sequence.size(), 0);
    // Remove the first element which defines the type of base modification.
    mm_base_mod_split.erase(mm_base_mod_split.begin(),
                            mm_base_mod_split.begin() + 1);

    int base_count = 0;
    int mm_delta = std::stoi(mm_base_mod_split[mm_split_idx]);
    for (int pos = 0; pos <= seq.size(); pos++) {
      if (seq[pos] == base) {
        if (base_count == mm_delta) {
          // If we attempt to fetch a value that is out of bounds, it
          // suggests hard-clipping was performed and we cannot reliably
          // use base modification information.
          if (ml_offset + mm_split_idx >= ml_values.size()) {
            LOG_FIRST_N(WARNING, 1) << "MM/ML values are out of bounds. "
                                       "base-modification information will be "
                                       "ignored.";
            return {};
          }
          // Convert int32 to uint8_t:
          base_modifications[pos] =
              ml_values[mm_split_idx + ml_offset].int_value;
          base_count = 0;
          mm_split_idx++;
          if (mm_split_idx >= mm_base_mod_split.size()) {
            // If we've reached the end of the mm_split, we're done.

            // Update the ml_offset
            ml_offset += mm_split_idx;

            std::string base_modification_str(
                reinterpret_cast<char*>(base_modifications.data()),
                base_modifications.size());
            // Reverse base modifications if they were aligned to the reverse
            // strand.
            if (read.alignment.position.reverse_strand) {
              std::reverse(base_modification_str.begin(),
                           base_modification_str.end());
            }

            if (result.find(std::string(modification_spec)) != result.end()) {
              // If the modification spec already exists, then values have
              // already been encoded on the forward or reverse strand, and
              // we need to merge the two.
              std::string merged_base_modifications(
                  base_modification_str.size(), 0);
              for (size_t i = 0; i < base_modification_str.size(); ++i) {
                merged_base_modifications[i] = std::max(
                    result[modification_spec][i], base_modification_str[i]);
              }
              result[modification_spec] = merged_base_modifications;
              break;
            } else {
              result.insert(std::make_pair(modification_spec,
                                           std::move(base_modification_str)));
              break;
            }
          }
          mm_delta = std::stoi(mm_base_mod_split[mm_split_idx]);
        } else {
          base_count += 1;
        }
      }
    }
  }
  return result;
}

// Assign aligned_quality. Depending on the use_original_base_quality_scores
// aligned_quality is read either from "QUAL" field or from "OQ" tag in SAM/BAM.
::nucleus::Status AssignAlignedQuality(const bam1_t* b,
                                       const SamReaderOptions& options,
                                       nucleus::ReadStruct* read_message) {
  const bam1_core_t* c = &b->core;
  // Use optional "OQ" tag.
  if (options.use_original_base_quality_scores()) {
    const auto& info = read_message->info;
    auto info_it = info.find(kOQ);
    if (info_it != read_message->info.end() && !info_it->second.empty()) {
      string* quality = &read_message->aligned_quality;
      const auto& oq_tag_value = *(info_it->second.begin());
      for (char c : oq_tag_value.string_value) {
        quality->push_back(static_cast<char>(c - 33));
      }
      return ::nucleus::Status();
    }
  } else {  // Use "QUAL" field.
    if (c->l_qseq) {
      uint8_t* quals = bam_get_qual(b);
      if (quals[0] != 0xff) {  // Not missing
        string* quality = &read_message->aligned_quality;
        quality->reserve(c->l_qseq);
        quality->assign(reinterpret_cast<char*>(quals), c->l_qseq);
        return ::nucleus::Status();
      }
    }
  }
  return ::nucleus::Status(absl::StatusCode::kNotFound,
                           "Could not read base quality scores");
}

namespace sam_reader_internal {

// Returns with tensorflow::error::Code::ABORTED if the read doesn't
// satisfy read requirements. When that happens, the function aborts early and
// doesn't fill the other fields such as aligned_sequence, which can be
// expensive in long reads.
::nucleus::Status ConvertToPb(const bam_hdr_t* h, const bam1_t* b,
                              const SamReaderOptions& options,
                              nucleus::ReadStruct* read_message) {
  CHECK(h != nullptr) << "BAM header cannot be null";
  CHECK(b != nullptr) << "BAM record cannot be null";
  CHECK(read_message != nullptr) << "Read record cannot be null";

  *read_message = nucleus::ReadStruct();

  NUCLEUS_RETURN_IF_ERROR(ValidateRecordContigIds(h, b));

  const bam1_core_t* c = &b->core;

  // Grab a bunch of basic information from the bam1_t record and put it into
  // our protobuf.
  read_message->fragment_name = bam_get_qname(b);
  read_message->fragment_length = c->isize;
  read_message->proper_placement = c->flag & BAM_FPROPER_PAIR;
  read_message->duplicate_fragment = c->flag & BAM_FDUP;
  read_message->failed_vendor_quality_checks = c->flag & BAM_FQCFAIL;
  read_message->secondary_alignment = c->flag & BAM_FSECONDARY;
  read_message->supplementary_alignment = c->flag & BAM_FSUPPLEMENTARY;

  // Set the pairing information, which has a bit of complex logic to it. The
  // read number and number_reads per fragment depends on whether the read is
  // paired and, if so, whether it's the first or second read.
  bool paired = c->flag & BAM_FPAIRED;
  read_message->read_number = c->flag & BAM_FREAD1 || !paired ? 0 : 1;
  read_message->number_reads = paired ? 2 : 1;

  if (options.has_read_requirements() &&
      !PartialReadSatisfiesRequirements(*read_message,
                                        options.read_requirements())) {
    return ::nucleus::Status(absl::StatusCode::kAborted,
                             "Read doesn't satisfy requirements.");
  }

  if (c->l_qseq) {
    // Convert the seq if it is present.
    string* read_seq = &read_message->aligned_sequence;
    read_seq->reserve(c->l_qseq);
    uint8_t* seq = bam_get_seq(b);  // seq is stored as 8-bit offsets.
    for (int i = 0; i < c->l_qseq; ++i) {
      // Convert the offsets to upper case characters by their offset in
      // the constant seq_nt16_str from htslib.
      read_seq->push_back(seq_nt16_str[bam_seqi(seq, i)]);
    }
  }

  if (!(c->flag & BAM_FUNMAP)) {
    // If the read is mapped, set the mapping information in read_message.
    read_message->has_alignment = true;
    auto* linear_alignment = &read_message->alignment;
    linear_alignment->mapping_quality = c->qual;

    if (c->n_cigar) {  // Convert our Cigar.
      uint32* cigar = bam_get_cigar(b);
      for (uint32 i = 0; i < c->n_cigar; ++i) {
        linear_alignment->cigar.push_back(nucleus::CigarOp());
        nucleus::CigarOp* cigar_unit = &linear_alignment->cigar.back();
        cigar_unit->operation = static_cast<nucleus::CigarOpType>(
            kHtslibCigarToProto[bam_cigar_op(cigar[i])]);
        cigar_unit->operation_length = bam_cigar_oplen(cigar[i]);
      }
    }

    if (c->tid >= 0 && c->tid < h->n_targets) {
      // tid >= 0 implies that the read is mapped and so has position info.
      auto* position = &linear_alignment->position;
      position->reference_name = h->target_name[c->tid];
      position->position = c->pos;
      position->reverse_strand = bam_is_rev(b);
    }
  }

  // Set the mates map position if the mate is not unmapped.
  // Note: According to https://samtools.github.io/hts-specs/SAMv1.pdf, RNEXT
  // field is set as '*' when the information is unavailable. htslib will
  // populate c->mtid with -1 if '*' is detected. Treat the mate as unmapped
  // even though the c->flag says otherwise.
  if (paired && !(c->flag & BAM_FMUNMAP) && c->mtid >= 0 &&
      c->mtid < h->n_targets) {
    read_message->has_next_mate_position = true;
    auto* mate_position = &read_message->next_mate_position;

    mate_position->reference_name = h->target_name[c->mtid];
    mate_position->position = c->mpos;
    mate_position->reverse_strand = bam_is_mrev(b);
  }

  // Parse out our read aux fields.
  ::nucleus::Status status = ParseAuxFields(b, options, read_message);
  if (!status.ok()) {
    // Not thread safe.
    static int counter = 0;
    if (counter++ < 1) {
      LOG(WARNING) << "Aux field parsing failure in read " << bam_get_qname(b)
                   << ": " << status;
    }
  }

  // Parse base modification fields.
  auto base_modifications = ParseBaseModifications(*read_message);

  for (const auto& [modification_spec, base_modification] :
       base_modifications) {
    read_message->base_modifications[modification_spec] = {
        base_modification.begin(), base_modification.end()};
  }

  // aligned_quality may be read from aux field "OQ", therefore
  // AssignAlignedQuality function should be called after ParseAuxFields.
  // If strip_base_quality_scores is set, fill aligned_quality with zeros (same
  // length as aligned_sequence) instead of reading real quality scores. This
  // maintains the size invariant that downstream code relies on, while
  // providing no quality information -- functionally equivalent to a BAM/CRAM
  // where QUAL is set to '*'.
  if (options.strip_base_quality_scores()) {
    read_message->aligned_quality.assign(b->core.l_qseq, '\0');
  } else {
    status = AssignAlignedQuality(b, options, read_message);
    if (!status.ok()) {
      LOG(WARNING) << "Could not read base quality scores " << bam_get_qname(b)
                   << ": " << status;
    }
  }

  return ::nucleus::Status();
}

}  // namespace sam_reader_internal

// Base class for SamFullFileIterable and SamQueryIterable.
// This class implements common functionality.
class SamIterableBase : public SamIterable {
 protected:
  virtual int next_sam_record() = 0;

 public:
  // Advance to the next record.
  StatusOr<bool> Next(nucleus::ReadStruct* out) override;

  // Base class constructor. Initializes common attrubutes.
  SamIterableBase(const SamReader* reader, htsFile* fp, bam_hdr_t* header);
  ~SamIterableBase() override;

 protected:
  htsFile* fp_;
  bam_hdr_t* header_;
  bam1_t* bam1_;
};

// Iterable class for traversing all BAM records in the file.
class SamFullFileIterable : public SamIterableBase {
 protected:
  virtual int next_sam_record();

 public:
  // Constructor is invoked via SamReader::Iterate.
  SamFullFileIterable(const SamReader* reader, htsFile* fp, bam_hdr_t* header);
};

// Iterable class for traversing BAM records returned in a query window.
class SamQueryIterable : public SamIterableBase {
 protected:
  virtual int next_sam_record();

 public:
  // Constructor will be invoked via SamReader::Query.
  SamQueryIterable(const SamReader* reader, htsFile* fp, bam_hdr_t* header,
                   hts_itr_t* iter);

  ~SamQueryIterable() override;

 private:
  hts_itr_t* iter_;
};

SamReader::SamReader(const string& reads_path, const SamReaderOptions& options,
                     htsFile* fp, bam_hdr_t* header, hts_idx_t* idx)
    : options_(options),
      fp_(fp),
      header_(header),
      idx_(idx),
      sampler_(options.downsample_fraction(), options.random_seed()) {
  CHECK(fp != nullptr) << "pointer to SAM/BAM cannot be null";
  CHECK(header_ != nullptr) << "pointer to header cannot be null";
  CHECK(options.aux_field_handling() ||
        !options.use_original_base_quality_scores())
      << "aux_field_handling must be true if use_original_quality_scores is "
         "set to true";
  bool oq_is_included = (options.aux_fields_to_keep().empty() ||
                         std::find(options.aux_fields_to_keep().begin(),
                                   options.aux_fields_to_keep().end(),
                                   kOQ) != options.aux_fields_to_keep().end());
  CHECK(oq_is_included || !options.use_original_base_quality_scores())
      << "aux_fields_to_keep must contain OQ or be empty (which means "
      << "including everything) if use_original_quality_scores is set to true.";

  sam_header_ = ParseSamHeader(header_);
}

StatusOr<std::unique_ptr<SamReader>> SamReader::FromFile(
    const string& reads_path, const string& ref_path,
    const SamReaderOptions& options) {
  // Validate that we support the requested read requirements.
  if (options.has_read_requirements() &&
      options.read_requirements().min_base_quality_mode() !=
          nucleus::genomics::v1::ReadRequirements::UNSPECIFIED &&
      options.read_requirements().min_base_quality_mode() !=
          nucleus::genomics::v1::ReadRequirements::ENFORCED_BY_CLIENT) {
    return ::nucleus::InvalidArgument(
        absl::StrCat("Unsupported min_base_quality mode in options ",
                     options.ShortDebugString()));
  }

  htsFile* fp = hts_open_x(reads_path, "r");
  if (!fp) {
    return ::nucleus::NotFound(absl::StrCat("Could not open ", reads_path));
  }

  if (options.hts_block_size() > 0) {
    LOG(INFO) << "Setting HTS_OPT_BLOCK_SIZE to " << options.hts_block_size();
    if (hts_set_opt(fp, HTS_OPT_BLOCK_SIZE, options.hts_block_size()) != 0)
      return ::nucleus::Unknown("Failed to set HTS_OPT_BLOCK_SIZE");
  }

  bam_hdr_t* header = sam_hdr_read(fp);
  if (header == nullptr) {
    string errmsg = absl::StrCat("bad SAM header: ", fp->fn);
    int retval = hts_close(fp);
    fp = nullptr;
    if (retval < 0) {
      return ::nucleus::Internal(
          absl::StrCat("hts_close() failed on file with ", errmsg));
    }
    return ::nucleus::Unknown(
        absl::StrCat("Could not parse file with ", errmsg));
  }

  hts_idx_t* idx = nullptr;
  if (FileTypeIsIndexable(fp->format)) {
    if (idx == nullptr) {
      idx = sam_index_load(fp, fp->fn);
    }
  }

  // If we are decoding a CRAM file and the user wants to override the path to
  // the reference FASTA used to decode the CRAM, set the CRAM_OPT_REFERENCE
  // in htslib.
  if (fp->format.format == cram) {
    if (!ref_path.empty()) {
      LOG(INFO) << "Setting CRAM reference path to '" << ref_path << "'";
      if (cram_set_option(fp->fp.cram, CRAM_OPT_REFERENCE, ref_path.c_str())) {
        return ::nucleus::Unknown(absl::StrCat(
            "Failed to set the CRAM_OPT_REFERENCE value to ", ref_path));
      }
    } else {
      // If |ref_path| is empty, assumes that the reference sequence is embedded
      // in the file.
      cram_set_option(fp->fp.cram, CRAM_OPT_NO_REF, 1);
    }
  }

  return std::unique_ptr<SamReader>(
      new SamReader(reads_path, options, fp, header, idx));
}

StatusOr<nucleus::genomics::v1::SamHeader> SamReader::ParseHeader(
    const string& reads_path) {
  htsFile* fp = hts_open_x(reads_path, "r");
  if (!fp) {
    return ::nucleus::NotFound(absl::StrCat("Could not open ", reads_path));
  }

  bam_hdr_t* header = sam_hdr_read(fp);
  if (header == nullptr) {
    string errmsg = absl::StrCat("bad SAM header: ", fp->fn);
    int retval = hts_close(fp);
    if (retval < 0) {
      return ::nucleus::Internal(
          absl::StrCat("hts_close() failed on file with ", errmsg));
    }
    return ::nucleus::Unknown(
        absl::StrCat("Could not parse file with ", errmsg));
  }

  nucleus::genomics::v1::SamHeader sam_header = ParseSamHeader(header);

  bam_hdr_destroy(header);
  hts_close(fp);

  return sam_header;
}

StatusOr<nucleus::genomics::v1::SamHeader> ParseSamHeader(
    const string& reads_path) {
  return SamReader::ParseHeader(reads_path);
}

SamReader::~SamReader() {
  if (fp_) {
    // We cannot return a value from the destructor, so the best we can do is
    // CHECK-fail if the Close() wasn't successful.
    NUCLEUS_CHECK_OK(Close());
  }
}

// Returns true if read should be returned to the client, or false otherwise.
bool SamReader::KeepRead(const nucleus::ReadStruct& read) const {
  return (!options_.has_read_requirements() ||
          sam_reader_internal::ReadSatisfiesRequirements(
              read, options_.read_requirements())) &&
         // Downsample if the downsampling fraction is set.
         // Note: The hot path in SamIterableBase::Next now calls
         // KeepDownsampled() before ConvertToPb for efficiency when
         // downsampling large BAMs. This function is retained for
         // compatibility and for callers outside the main iteration loop.
         (options_.downsample_fraction() == 0.0 || sampler_.Keep());
}

// Checks only the downsampling decision, advancing the RNG state. This is
// separated from KeepRead so the sampler can be evaluated before the expensive
// ConvertToPb call in the iteration hot path.
bool SamReader::KeepDownsampled() const {
  return options_.downsample_fraction() == 0.0 || sampler_.Keep();
}

StatusOr<std::shared_ptr<SamIterable>> SamReader::Iterate() const {
  if (fp_ == nullptr)
    return ::nucleus::FailedPrecondition("Cannot Iterate a closed SamReader.");
  return StatusOr<std::shared_ptr<SamIterable>>(
      MakeIterable<SamFullFileIterable>(this, fp_, header_));
}

StatusOr<std::shared_ptr<SamIterable>> SamReader::Query(
    const RangeStruct& region) const {
  if (fp_ == nullptr)
    return ::nucleus::FailedPrecondition("Cannot Query a closed SamReader.");
  if (!HasIndex()) {
    return ::nucleus::FailedPrecondition("Cannot query without an index");
  }

  const int tid = bam_name2id(header_, region.reference_name.c_str());
  if (tid < 0) {
    return ::nucleus::NotFound(
        absl::StrCat("Unknown reference_name '", region.reference_name, "'"));
  }

  // Note that query is 0-based inclusive on start and exclusive on end,
  // matching exactly the logic of our Range.
  hts_itr_t* iter = sam_itr_queryi(idx_, tid, region.start, region.end);
  if (iter == nullptr) {
    // The region isn't valid according to sam_itr_query(), blow up.
    return ::nucleus::NotFound(
        absl::StrCat("region '", region.reference_name, ":", region.start, "-",
                     region.end, "' specifies an unknown reference interval"));
  }

  return StatusOr<std::shared_ptr<SamIterable>>(
      MakeIterable<SamQueryIterable>(this, fp_, header_, iter));
}

StatusOr<std::shared_ptr<SamIterable>> SamReader::Query(
    const Range& region) const {
  return Query(ProtoToRangeStruct(region));
}

::nucleus::Status SamReader::Close() {
  if (HasIndex()) {
    hts_idx_destroy(idx_);
    idx_ = nullptr;
  }
  bam_hdr_destroy(header_);
  header_ = nullptr;
  int retval = hts_close(fp_);
  fp_ = nullptr;
  if (retval < 0) {
    return ::nucleus::Internal("hts_close() failed");
  } else {
    return ::nucleus::Status();
  }
}

// Iterable class definitions.

StatusOr<bool> SamIterableBase::Next(nucleus::ReadStruct* out) {
  NUCLEUS_RETURN_IF_ERROR(CheckIsAlive());
  const SamReader* sam_reader = static_cast<const SamReader*>(reader_);
  const auto& options = sam_reader->options();
  const bool has_requirements = options.has_read_requirements();
  const bool has_downsampling = options.downsample_fraction() != 0.0;

  // Fast path: when downsampling is active, check requirements and the sampler
  // on the raw bam1_t record BEFORE the expensive ConvertToPb conversion.
  // This avoids protobuf construction, CIGAR parsing, aux field parsing,
  // base modification parsing, and string allocations for dropped reads.
  // The RNG call order is preserved: sampler_.Keep() is called for exactly the
  // reads that pass requirements, in the same order as the original code path.
  if (has_downsampling) {
    while (true) {
      int code = next_sam_record();
      if (code == -1) {
        return false;
      } else if (code < -1) {
        return ::nucleus::DataLoss("Failed to parse SAM record");
      }
      NUCLEUS_RETURN_IF_ERROR(
          sam_reader_internal::ValidateRecordContigIds(header_, bam1_));

      // Check requirements directly on the raw bam1_t fields (flags, mapq,
      // tid/mtid). This mirrors the combined checks of
      // PartialReadSatisfiesRequirements and ReadSatisfiesRequirements.
      if (has_requirements &&
          !RawReadSatisfiesRequirements(bam1_,
                                        options.read_requirements())) {
        continue;
      }

      // Advance the RNG and skip if downsampled out. This is the key
      // optimization: we avoid ConvertToPb for all rejected reads.
      if (!sam_reader->KeepDownsampled()) {
        continue;
      }

      // Read passed both requirements and downsampling; do the full
      // conversion. ConvertToPb will re-check PartialReadSatisfiesRequirements
      // internally (redundant but harmless and keeps ConvertToPb self-contained
      // for other callers).
      ::nucleus::Status status =
          sam_reader_internal::ConvertToPb(header_, bam1_, options, out);
      if (status.code() == absl::StatusCode::kAborted) {
        // Should not happen since we pre-checked, but handle defensively.
        continue;
      }
      NUCLEUS_RETURN_IF_ERROR(status);
      return true;
    }
  }

  // Original path: no downsampling active. Requirements are checked via
  // ConvertToPb (partial) and KeepRead (full).
  do {
    int code = next_sam_record();
    if (code == -1) {
      return false;
    } else if (code < -1) {
      return ::nucleus::DataLoss("Failed to parse SAM record");
    }
    NUCLEUS_RETURN_IF_ERROR(
        sam_reader_internal::ValidateRecordContigIds(header_, bam1_));
    ::nucleus::Status status =
        sam_reader_internal::ConvertToPb(header_, bam1_, options, out);
    if (status.code() == absl::StatusCode::kAborted) {
      continue;
    }
    NUCLEUS_RETURN_IF_ERROR(status);
  } while (!sam_reader->KeepRead(*out));
  return true;
}

SamIterableBase::SamIterableBase(const SamReader* reader, htsFile* fp,
                                 bam_hdr_t* header)
    : Iterable(reader), fp_(fp), header_(header), bam1_(bam_init1()) {}

SamIterableBase::~SamIterableBase() { bam_destroy1(bam1_); }

int SamFullFileIterable::next_sam_record() {
  // sam_read1 docs say: >= 0 on successfully reading a new record,
  // -1 on end of stream, < -1 on error.
  // Get next from file; return false if no more records to be had.
  return sam_read1(fp_, header_, bam1_);
}

SamFullFileIterable::SamFullFileIterable(const SamReader* reader, htsFile* fp,
                                         bam_hdr_t* header)
    : SamIterableBase(reader, fp, header) {}

int SamQueryIterable::next_sam_record() {
  return sam_itr_next(fp_, iter_, bam1_);
}

SamQueryIterable::~SamQueryIterable() { hts_itr_destroy(iter_); }

SamQueryIterable::SamQueryIterable(const SamReader* reader, htsFile* fp,
                                   bam_hdr_t* header, hts_itr_t* iter)
    : SamIterableBase(reader, fp, header), iter_(iter) {}

}  // namespace nucleus
