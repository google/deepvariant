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

#if true  // Trick to stop tooling from moving the #include around.
// MUST appear before any standard headers are included.
#include "pybind11/pybind11.h"
#endif

#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "deepvariant/deep_variant_call_struct.h"
#include "deepvariant/protos/deepvariant.pb.h"
#include "absl/container/flat_hash_map.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/str_join.h"
#include "third_party/nucleus/io/variant_struct.h"
#include "pybind11/operators.h"
#include "pybind11/pytypes.h"
#include "pybind11/stl.h"
#include "pybind11_abseil/absl_casters.h"

namespace py = pybind11;

PYBIND11_MODULE(deep_variant_call_struct, m) {
  py::module_::import("third_party.nucleus.io.python.variant_struct");
  m.doc() =
      "DeepVariantCallStruct, ReadSupportStruct, and AltAlleleIndicesStruct: "
      "native C++ representations for zero-copy pybind";

  // --------------------------------------------------------------------------
  // ReadSupportStruct binding
  // --------------------------------------------------------------------------
  py::class_<
      learning::genomics::deepvariant::ReadSupportStruct,
      std::shared_ptr<learning::genomics::deepvariant::ReadSupportStruct>>(
      m, "ReadSupportStruct")
      .def(py::init([](std::string read_name, bool is_low_quality,
                       int32_t mapping_quality, int32_t average_base_quality,
                       bool is_reverse_strand, bool is_methylated,
                       std::string sample_name, int32_t methylation_level) {
             auto r = std::make_shared<
                 learning::genomics::deepvariant::ReadSupportStruct>();
             r->read_name = std::move(read_name);
             r->is_low_quality = is_low_quality;
             r->mapping_quality = mapping_quality;
             r->average_base_quality = average_base_quality;
             r->is_reverse_strand = is_reverse_strand;
             r->is_methylated = is_methylated;
             r->sample_name = std::move(sample_name);
             r->methylation_level = methylation_level;
             return r;
           }),
           py::arg("read_name") = "", py::arg("is_low_quality") = false,
           py::arg("mapping_quality") = 0, py::arg("average_base_quality") = 0,
           py::arg("is_reverse_strand") = false,
           py::arg("is_methylated") = false, py::arg("sample_name") = "",
           py::arg("methylation_level") = 0)
      .def_readwrite(
          "read_name",
          &learning::genomics::deepvariant::ReadSupportStruct::read_name)
      .def_readwrite(
          "is_low_quality",
          &learning::genomics::deepvariant::ReadSupportStruct::is_low_quality)
      .def_readwrite(
          "mapping_quality",
          &learning::genomics::deepvariant::ReadSupportStruct::mapping_quality)
      .def_readwrite("average_base_quality",
                     &learning::genomics::deepvariant::ReadSupportStruct::
                         average_base_quality)
      .def_readwrite("is_reverse_strand",
                     &learning::genomics::deepvariant::ReadSupportStruct::
                         is_reverse_strand)
      .def_readwrite(
          "is_methylated",
          &learning::genomics::deepvariant::ReadSupportStruct::is_methylated)
      .def_readwrite(
          "sample_name",
          &learning::genomics::deepvariant::ReadSupportStruct::sample_name)
      .def_readwrite("methylation_level",
                     &learning::genomics::deepvariant::ReadSupportStruct::
                         methylation_level)
      .def(py::pickle(
          [](const learning::genomics::deepvariant::ReadSupportStruct& self) {
            return py::make_tuple(
                self.read_name, self.is_low_quality, self.mapping_quality,
                self.average_base_quality, self.is_reverse_strand,
                self.is_methylated, self.sample_name, self.methylation_level);
          },
          [](py::tuple t) {
            if (t.size() != 8) {
              throw std::runtime_error("Invalid state for ReadSupportStruct!");
            }
            auto r = std::make_shared<
                learning::genomics::deepvariant::ReadSupportStruct>();
            r->read_name = t[0].cast<std::string>();
            r->is_low_quality = t[1].cast<bool>();
            r->mapping_quality = t[2].cast<int32_t>();
            r->average_base_quality = t[3].cast<int32_t>();
            r->is_reverse_strand = t[4].cast<bool>();
            r->is_methylated = t[5].cast<bool>();
            r->sample_name = t[6].cast<std::string>();
            r->methylation_level = t[7].cast<int32_t>();
            return r;
          }))
      .def(py::self == py::self)
      .def(py::self != py::self)
      .def("__repr__",
           [](const learning::genomics::deepvariant::ReadSupportStruct& self) {
             return absl::StrCat("ReadSupport(read_name='", self.read_name,
                                 "')");
           })
      .def(
          "to_proto",
          [](const learning::genomics::deepvariant::ReadSupportStruct& self) {
            learning::genomics::deepvariant::DeepVariantCall::ReadSupport
                proto = self.ToProto();
            std::string s;
            proto.SerializeToString(&s);
            py::object py_module = py::module_::import(
                "deepvariant.protos.deepvariant_pb2");
            py::object proto_cls =
                py_module.attr("DeepVariantCall").attr("ReadSupport");
            py::object out = proto_cls();
            out.attr("ParseFromString")(py::bytes(s));
            return out;
          })
      .def_static("from_proto", [](py::object py_proto) {
        std::string s =
            py_proto.attr("SerializeToString")().cast<std::string>();
        learning::genomics::deepvariant::DeepVariantCall::ReadSupport proto;
        if (!proto.ParseFromString(s)) {
          throw std::runtime_error("Failed to parse ReadSupport proto");
        }
        return learning::genomics::deepvariant::ReadSupportStruct::FromProto(
            proto);
      });

  // --------------------------------------------------------------------------
  // AltAlleleIndicesStruct binding
  // --------------------------------------------------------------------------
  py::class_<
      learning::genomics::deepvariant::AltAlleleIndicesStruct,
      std::shared_ptr<learning::genomics::deepvariant::AltAlleleIndicesStruct>>(
      m, "AltAlleleIndicesStruct")
      .def(py::init([](std::vector<int32_t> indices) {
             auto a = std::make_shared<
                 learning::genomics::deepvariant::AltAlleleIndicesStruct>();
             a->indices = std::move(indices);
             return a;
           }),
           py::arg("indices") = std::vector<int32_t>())
      .def_readwrite(
          "indices",
          &learning::genomics::deepvariant::AltAlleleIndicesStruct::indices)
      .def(py::pickle(
          [](const learning::genomics::deepvariant::AltAlleleIndicesStruct&
                 self) { return py::make_tuple(self.indices); },
          [](py::tuple t) {
            if (t.size() != 1) {
              throw std::runtime_error(
                  "Invalid state for AltAlleleIndicesStruct!");
            }
            auto a = std::make_shared<
                learning::genomics::deepvariant::AltAlleleIndicesStruct>();
            a->indices = t[0].cast<std::vector<int32_t>>();
            return a;
          }))
      .def(py::self == py::self)
      .def(py::self != py::self)
      .def("__repr__",
           [](const learning::genomics::deepvariant::AltAlleleIndicesStruct&
                  self) {
             return absl::StrCat("AltAlleleIndices([",
                                 absl::StrJoin(self.indices, ", "), "])");
           })
      .def(
          "to_proto",
          [](const learning::genomics::deepvariant::AltAlleleIndicesStruct&
                 self) {
            learning::genomics::deepvariant::CallVariantsOutput::
                AltAlleleIndices proto = self.ToProto();
            std::string s;
            proto.SerializeToString(&s);
            py::object py_module = py::module_::import(
                "deepvariant.protos.deepvariant_pb2");
            py::object proto_cls =
                py_module.attr("CallVariantsOutput").attr("AltAlleleIndices");
            py::object out = proto_cls();
            out.attr("ParseFromString")(py::bytes(s));
            return out;
          })
      .def_static("from_proto", [](py::object py_proto) {
        std::string s =
            py_proto.attr("SerializeToString")().cast<std::string>();
        learning::genomics::deepvariant::CallVariantsOutput::AltAlleleIndices
            proto;
        if (!proto.ParseFromString(s)) {
          throw std::runtime_error("Failed to parse AltAlleleIndices proto");
        }
        return learning::genomics::deepvariant::AltAlleleIndicesStruct::
            FromProto(proto);
      });

  // --------------------------------------------------------------------------
  // DeepVariantCallStruct binding
  // --------------------------------------------------------------------------
  py::class_<
      learning::genomics::deepvariant::DeepVariantCallStruct,
      std::shared_ptr<learning::genomics::deepvariant::DeepVariantCallStruct>>(
      m, "DeepVariantCallStruct")
      .def(
          py::init(
              [](nucleus::VariantStruct variant,
                 absl::flat_hash_map<std::string, std::vector<std::string>>
                     allele_support,
                 absl::flat_hash_map<std::string, std::vector<std::string>>
                     rejected_allele_support,
                 absl::flat_hash_map<std::string, float> allele_frequency,
                 std::vector<std::string> ref_support,
                 absl::flat_hash_map<
                     std::string,
                     std::vector<
                         learning::genomics::deepvariant::ReadSupportStruct>>
                     allele_support_ext,
                 std::vector<learning::genomics::deepvariant::ReadSupportStruct>
                     ref_support_ext,
                 absl::flat_hash_map<int32_t, int32_t>
                     allele_frequency_at_position,
                 std::vector<
                     learning::genomics::deepvariant::AltAlleleIndicesStruct>
                     make_examples_alt_allele_indices,
                 float methylation_p_value) {
                auto d = std::make_shared<
                    learning::genomics::deepvariant::DeepVariantCallStruct>();
                d->variant = std::move(variant);
                d->allele_support = std::move(allele_support);
                d->rejected_allele_support = std::move(rejected_allele_support);
                d->allele_frequency = std::move(allele_frequency);
                d->ref_support = std::move(ref_support);
                d->allele_support_ext = std::move(allele_support_ext);
                d->ref_support_ext = std::move(ref_support_ext);
                d->allele_frequency_at_position =
                    std::move(allele_frequency_at_position);
                d->make_examples_alt_allele_indices =
                    std::move(make_examples_alt_allele_indices);
                d->methylation_p_value = methylation_p_value;
                return d;
              }),
          py::arg("variant") = nucleus::VariantStruct(),
          py::arg("allele_support") =
              absl::flat_hash_map<std::string, std::vector<std::string>>(),
          py::arg("rejected_allele_support") =
              absl::flat_hash_map<std::string, std::vector<std::string>>(),
          py::arg("allele_frequency") =
              absl::flat_hash_map<std::string, float>(),
          py::arg("ref_support") = std::vector<std::string>(),
          py::arg("allele_support_ext") = absl::flat_hash_map<
              std::string,
              std::vector<
                  learning::genomics::deepvariant::ReadSupportStruct>>(),
          py::arg("ref_support_ext") =
              std::vector<learning::genomics::deepvariant::ReadSupportStruct>(),
          py::arg("allele_frequency_at_position") =
              absl::flat_hash_map<int32_t, int32_t>(),
          py::arg("make_examples_alt_allele_indices") = std::vector<
              learning::genomics::deepvariant::AltAlleleIndicesStruct>(),
          py::arg("methylation_p_value") = 0.0f)
      .def_readwrite(
          "variant",
          &learning::genomics::deepvariant::DeepVariantCallStruct::variant)
      .def_readwrite("allele_support",
                     &learning::genomics::deepvariant::DeepVariantCallStruct::
                         allele_support)
      .def_readwrite("rejected_allele_support",
                     &learning::genomics::deepvariant::DeepVariantCallStruct::
                         rejected_allele_support)
      .def_readwrite("allele_frequency",
                     &learning::genomics::deepvariant::DeepVariantCallStruct::
                         allele_frequency)
      .def_readwrite(
          "ref_support",
          &learning::genomics::deepvariant::DeepVariantCallStruct::ref_support)
      .def_readwrite("allele_support_ext",
                     &learning::genomics::deepvariant::DeepVariantCallStruct::
                         allele_support_ext)
      .def_readwrite("ref_support_ext",
                     &learning::genomics::deepvariant::DeepVariantCallStruct::
                         ref_support_ext)
      .def_readwrite("allele_frequency_at_position",
                     &learning::genomics::deepvariant::DeepVariantCallStruct::
                         allele_frequency_at_position)
      .def_readwrite("make_examples_alt_allele_indices",
                     &learning::genomics::deepvariant::DeepVariantCallStruct::
                         make_examples_alt_allele_indices)
      .def_readwrite("methylation_p_value",
                     &learning::genomics::deepvariant::DeepVariantCallStruct::
                         methylation_p_value)
      .def(py::pickle(
          [](const learning::genomics::deepvariant::DeepVariantCallStruct&
                 self) {
            return py::make_tuple(self.variant, self.allele_support,
                                  self.rejected_allele_support,
                                  self.allele_frequency, self.ref_support,
                                  self.allele_support_ext, self.ref_support_ext,
                                  self.allele_frequency_at_position,
                                  self.make_examples_alt_allele_indices,
                                  self.methylation_p_value);
          },
          [](py::tuple t) {
            if (t.size() != 10) {
              throw std::runtime_error(
                  "Invalid state for DeepVariantCallStruct!");
            }
            auto d = std::make_shared<
                learning::genomics::deepvariant::DeepVariantCallStruct>();
            d->variant = t[0].cast<nucleus::VariantStruct>();
            d->allele_support = t[1].cast<
                absl::flat_hash_map<std::string, std::vector<std::string>>>();
            d->rejected_allele_support = t[2].cast<
                absl::flat_hash_map<std::string, std::vector<std::string>>>();
            d->allele_frequency =
                t[3].cast<absl::flat_hash_map<std::string, float>>();
            d->ref_support = t[4].cast<std::vector<std::string>>();
            d->allele_support_ext = t[5].cast<absl::flat_hash_map<
                std::string, std::vector<learning::genomics::deepvariant::
                                             ReadSupportStruct>>>();
            d->ref_support_ext = t[6].cast<std::vector<
                learning::genomics::deepvariant::ReadSupportStruct>>();
            d->allele_frequency_at_position =
                t[7].cast<absl::flat_hash_map<int32_t, int32_t>>();
            d->make_examples_alt_allele_indices = t[8].cast<std::vector<
                learning::genomics::deepvariant::AltAlleleIndicesStruct>>();
            d->methylation_p_value = t[9].cast<float>();
            return d;
          }))
      .def(py::self == py::self)
      .def(py::self != py::self)
      .def("__repr__",
           [](const learning::genomics::deepvariant::DeepVariantCallStruct&
                  self) {
             return absl::StrCat("DeepVariantCall(variant=",
                                 self.variant.reference_name, ":",
                                 self.variant.start, "-", self.variant.end,
                                 ")");
           })
      .def(
          "to_proto",
          [](const learning::genomics::deepvariant::DeepVariantCallStruct&
                 self) {
            learning::genomics::deepvariant::DeepVariantCall proto =
                self.ToProto();
            std::string s;
            proto.SerializeToString(&s);
            py::object py_module = py::module_::import(
                "deepvariant.protos.deepvariant_pb2");
            py::object proto_cls = py_module.attr("DeepVariantCall");
            py::object out = proto_cls();
            out.attr("ParseFromString")(py::bytes(s));
            return out;
          })
      .def_static("from_proto", [](py::object py_proto) {
        std::string s =
            py_proto.attr("SerializeToString")().cast<std::string>();
        learning::genomics::deepvariant::DeepVariantCall proto;
        if (!proto.ParseFromString(s)) {
          throw std::runtime_error("Failed to parse DeepVariantCall proto");
        }
        return learning::genomics::deepvariant::DeepVariantCallStruct::
            FromProto(proto);
      });
}
