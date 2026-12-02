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
#include <string>

#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/protos/range.pb.h"
#include "pybind11/operators.h"
#include "pybind11/stl.h"

namespace py = pybind11;

PYBIND11_MODULE(range_struct, m) {
  m.doc() = "RangeStruct: native C++ range representation for zero-copy pybind";

  py::class_<nucleus::RangeStruct, std::shared_ptr<nucleus::RangeStruct>>(
      m, "RangeStruct")
      .def(py::init<>())
      .def(py::init<std::string, int64_t, int64_t>(), py::arg("reference_name"),
           py::arg("start"), py::arg("end"))
      .def_readwrite("reference_name", &nucleus::RangeStruct::reference_name)
      .def_readwrite("start", &nucleus::RangeStruct::start)
      .def_readwrite("end", &nucleus::RangeStruct::end)
      .def(py::self == py::self)
      .def(py::self != py::self)
      .def(py::self < py::self)
      .def(py::self <= py::self)
      .def(py::self > py::self)
      .def(py::self >= py::self)
      .def("__hash__",
           [](const nucleus::RangeStruct& self) {
             return py::hash(
                 py::make_tuple(self.reference_name, self.start, self.end));
           })
      .def(py::pickle(
          [](const nucleus::RangeStruct& self) {
            return py::make_tuple(self.reference_name, self.start, self.end);
          },
          [](py::tuple t) {
            if (t.size() != 3) {
              throw std::runtime_error("Invalid state for RangeStruct!");
            }
            return nucleus::RangeStruct(t[0].cast<std::string>(),
                                        t[1].cast<int64_t>(),
                                        t[2].cast<int64_t>());
          }))
      .def("__repr__",
           [](const nucleus::RangeStruct& self) {
             return "RangeStruct(reference_name='" + self.reference_name +
                    "', start=" + std::to_string(self.start) +
                    ", end=" + std::to_string(self.end) + ")";
           })
      .def("__str__", &nucleus::RangeStruct::ToString)
      .def("CopyFrom", [](nucleus::RangeStruct& self,
                          const nucleus::RangeStruct& other) { self = other; })
      .def("Clear",
           [](nucleus::RangeStruct& self) { self = nucleus::RangeStruct(); })
      .def("size", &nucleus::RangeStruct::size)
      .def("is_empty", &nucleus::RangeStruct::is_empty)
      .def("contains", py::overload_cast<int64_t>(
                           &nucleus::RangeStruct::contains, py::const_))
      .def("contains", py::overload_cast<const nucleus::RangeStruct&>(
                           &nucleus::RangeStruct::contains, py::const_))
      .def("overlaps", &nucleus::RangeStruct::overlaps)
      .def("to_tuple", [](const nucleus::RangeStruct& self) {
        return py::make_tuple(self.reference_name, self.start, self.end);
      });

  m.def("RangeStructFromProto", [](py::object py_proto) {
    std::string s = py_proto.attr("SerializeToString")().cast<std::string>();
    nucleus::genomics::v1::Range range_proto;
    if (!range_proto.ParseFromString(s)) {
      throw std::runtime_error("Failed to parse Range proto");
    }
    return nucleus::ProtoToRangeStruct(range_proto);
  });

  m.def("RangeStructToProto",
        [](py::object py_proto, const nucleus::RangeStruct& range_struct) {
          nucleus::genomics::v1::Range range_proto =
              nucleus::RangeStructToProto(range_struct);
          std::string s;
          range_proto.SerializeToString(&s);
          py_proto.attr("ParseFromString")(py::bytes(s));
        });
}
