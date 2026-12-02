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
 *
 */

// Pybind11 bindings for ReadStruct and related types.
// This module exposes ReadStruct as a Python class with attribute-style access,
// matching the existing proto attribute names for minimal code churn.

#if true  // Trick to stop tooling from moving the #include around.
// MUST appear before any standard headers are included.
#include "pybind11/pybind11.h"
#endif

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "third_party/nucleus/io/read_struct.h"
#include "pybind11/stl.h"

namespace py = pybind11;

PYBIND11_MODULE(read_struct, m) {
  m.doc() = "ReadStruct: native C++ read representation for zero-copy pybind";

  py::enum_<nucleus::CigarOpType>(m, "CigarOpType")
      .value("OPERATION_UNSPECIFIED",
             nucleus::CigarOpType::OPERATION_UNSPECIFIED)
      .value("ALIGNMENT_MATCH", nucleus::CigarOpType::ALIGNMENT_MATCH)
      .value("INSERT", nucleus::CigarOpType::INSERT)
      .value("DELETE", nucleus::CigarOpType::DELETE)
      .value("SKIP", nucleus::CigarOpType::SKIP)
      .value("CLIP_SOFT", nucleus::CigarOpType::CLIP_SOFT)
      .value("CLIP_HARD", nucleus::CigarOpType::CLIP_HARD)
      .value("PAD", nucleus::CigarOpType::PAD)
      .value("SEQUENCE_MATCH", nucleus::CigarOpType::SEQUENCE_MATCH)
      .value("SEQUENCE_MISMATCH", nucleus::CigarOpType::SEQUENCE_MISMATCH);

  py::class_<nucleus::CigarOp>(m, "CigarOp")
      .def(py::init<>())
      .def(py::init([](nucleus::CigarOpType op, int64_t len) {
             nucleus::CigarOp co;
             co.operation = op;
             co.operation_length = len;
             return co;
           }),
           py::arg("operation"), py::arg("operation_length"))
      .def_readwrite("operation", &nucleus::CigarOp::operation)
      .def_readwrite("operation_length", &nucleus::CigarOp::operation_length)
      .def("__repr__", [](const nucleus::CigarOp& co) {
        return "<CigarOp op=" + std::to_string(static_cast<int>(co.operation)) +
               " len=" + std::to_string(co.operation_length) + ">";
      });

  py::class_<nucleus::ReadPosition>(m, "ReadPosition")
      .def(py::init<>())
      .def_readwrite("reference_name", &nucleus::ReadPosition::reference_name)
      .def_readwrite("position", &nucleus::ReadPosition::position)
      .def_readwrite("reverse_strand", &nucleus::ReadPosition::reverse_strand)
      .def("CopyFrom",
           [](nucleus::ReadPosition& self, const nucleus::ReadPosition& other) {
             self = other;
           });

  py::class_<nucleus::ReadAlignment>(m, "ReadAlignment")
      .def(py::init<>())
      .def_readwrite("position", &nucleus::ReadAlignment::position)
      .def_readwrite("mapping_quality",
                     &nucleus::ReadAlignment::mapping_quality)
      .def_readwrite("cigar", &nucleus::ReadAlignment::cigar)
      .def("Clear", [](nucleus::ReadAlignment& self) {
        self = nucleus::ReadAlignment();
      });

  py::class_<nucleus::InfoValue>(m, "InfoValue")
      .def(py::init<>())
      .def(py::init<int32_t>(), py::arg("int_value"))
      .def(py::init<double>(), py::arg("number_value"))
      .def(py::init<const std::string&>(), py::arg("string_value"))
      .def_readwrite("type", &nucleus::InfoValue::type)
      .def_readwrite("number_value", &nucleus::InfoValue::number_value)
      .def_readwrite("int_value", &nucleus::InfoValue::int_value)
      .def_readwrite("string_value", &nucleus::InfoValue::string_value)
      .def("CopyFrom", [](nucleus::InfoValue& self,
                          const nucleus::InfoValue& other) { self = other; })
      .def("__repr__", [](const nucleus::InfoValue& iv) {
        switch (iv.type) {
          case nucleus::InfoValue::kInt:
            return std::string("InfoValue(int=") +
                   std::to_string(iv.int_value) + ")";
          case nucleus::InfoValue::kNumber:
            return std::string("InfoValue(number=") +
                   std::to_string(iv.number_value) + ")";
          case nucleus::InfoValue::kString:
            return std::string("InfoValue(string='") + iv.string_value + "')";
          default:
            return std::string("InfoValue(null)");
        }
      });

  py::class_<nucleus::ReadStruct, std::shared_ptr<nucleus::ReadStruct>>(
      m, "ReadStruct")
      .def(py::init<>())
      .def_readwrite("id", &nucleus::ReadStruct::id)
      .def_readwrite("read_group_id", &nucleus::ReadStruct::read_group_id)
      .def_readwrite("read_group_set_id",
                     &nucleus::ReadStruct::read_group_set_id)
      .def_readwrite("fragment_name", &nucleus::ReadStruct::fragment_name)
      .def_readwrite("has_alignment", &nucleus::ReadStruct::has_alignment)
      .def_readwrite("has_next_mate_position",
                     &nucleus::ReadStruct::has_next_mate_position)
      .def_readwrite("alignment", &nucleus::ReadStruct::alignment)
      .def_readwrite("aligned_sequence", &nucleus::ReadStruct::aligned_sequence)
      .def_readwrite("aligned_quality", &nucleus::ReadStruct::aligned_quality)
      .def_readwrite("read_number", &nucleus::ReadStruct::read_number)
      .def_readwrite("number_reads", &nucleus::ReadStruct::number_reads)
      .def_readwrite("fragment_length", &nucleus::ReadStruct::fragment_length)
      .def_readwrite("proper_placement", &nucleus::ReadStruct::proper_placement)
      .def_readwrite("duplicate_fragment",
                     &nucleus::ReadStruct::duplicate_fragment)
      .def_readwrite("failed_vendor_quality_checks",
                     &nucleus::ReadStruct::failed_vendor_quality_checks)
      .def_readwrite("secondary_alignment",
                     &nucleus::ReadStruct::secondary_alignment)
      .def_readwrite("supplementary_alignment",
                     &nucleus::ReadStruct::supplementary_alignment)
      .def_readwrite("next_mate_position",
                     &nucleus::ReadStruct::next_mate_position)
      .def_readwrite("info", &nucleus::ReadStruct::info)
      .def_readwrite("base_modifications",
                     &nucleus::ReadStruct::base_modifications)
      .def_readwrite("info_field_type", &nucleus::ReadStruct::info_field_type)
      .def("clear_info", [](nucleus::ReadStruct& self,
                            const std::string& key) { self.info.erase(key); })
      .def("add_info_int",
           [](nucleus::ReadStruct& self, const std::string& key, int val) {
             nucleus::InfoValue iv;
             iv.type = nucleus::InfoValue::kInt;
             iv.int_value = val;
             self.info[key].push_back(iv);
           })
      .def("add_info_string",
           [](nucleus::ReadStruct& self, const std::string& key,
              const std::string& val) {
             nucleus::InfoValue iv;
             iv.type = nucleus::InfoValue::kString;
             iv.string_value = val;
             self.info[key].push_back(iv);
           })
      .def("get_info_values",
           [](nucleus::ReadStruct& self, const std::string& key) {
             return self.info[key];
           })
      .def("set_info",
           [](nucleus::ReadStruct& self, const std::string& key,
              const std::vector<nucleus::InfoValue>& vals) {
             self.info[key] = vals;
           })
      .def("CopyFrom", [](nucleus::ReadStruct& self,
                          const nucleus::ReadStruct& other) { self = other; })
      .def("__repr__", [](const nucleus::ReadStruct& r) {
        return "<ReadStruct name='" + r.fragment_name +
               "' seq_len=" + std::to_string(r.aligned_sequence.size()) + ">";
      });

  m.def("ReadStructFromProto", [](py::object py_proto) {
    std::string s = py_proto.attr("SerializeToString")().cast<std::string>();
    nucleus::genomics::v1::Read read_proto;
    read_proto.ParseFromString(s);
    return nucleus::ProtoToReadStruct(read_proto);
  });

  m.def("ReadStructToProto",
        [](py::object py_proto, const nucleus::ReadStruct& read_struct) {
          nucleus::genomics::v1::Read read_proto =
              nucleus::ReadStructToProto(read_struct);
          std::string s;
          read_proto.SerializeToString(&s);
          py_proto.attr("ParseFromString")(py::bytes(s));
        });
}
