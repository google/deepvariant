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

#include "third_party/nucleus/core/statusor.h"
#include "third_party/nucleus/io/read_struct.h"
#include "pybind11/cast.h"
#if true  // Trick to stop tooling from moving the #include around.
// MUST appear before any standard headers are included.
#include <pybind11/pybind11.h>
#endif

#include <pybind11/stl.h>

#include "third_party/nucleus/core/python/type_caster_nucleus_status.h"
#include "third_party/nucleus/core/python/type_caster_nucleus_statusor.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/io/sam_reader.h"
#include "third_party/nucleus/util/python/type_caster_nucleus_proto_ptr.h"
#include "pybind11_protobuf/native_proto_caster.h"

namespace py = pybind11;

PYBIND11_MODULE(sam_reader, m) {
  pybind11_protobuf::ImportNativeProtoCasters();
  // Import the read_struct module so pybind11 knows about ReadStruct.
  py::module_::import("third_party.nucleus.io.python.read_struct");
  using namespace ::nucleus;  // NOLINT

  py::classh<SamReader>(m, "SamReader")
      .def_static(
          "from_file",
          py::overload_cast<const string&, const string&,
                            const nucleus::genomics::v1::SamReaderOptions&>(
              &SamReader::FromFile),
          py::arg("reads_path"), py::arg("ref_path"), py::arg("options"))
      .def_static("parse_header",
                  py::overload_cast<const string&>(&SamReader::ParseHeader),
                  py::arg("reads_path"))
      .def("iterate",
           [](SamReader& self) {
             auto it = self.Iterate();
             if (!it.ok()) {
               throw py::value_error(it.status().ToString());
             }
             if (it.ValueOrDie() == nullptr) {
               throw py::value_error(
                   "Cannot create concurrent iterator on SamReader. Another "
                   "iterator is still active. Try wrapping your call to the "
                   "iterator in a `with` block or materializing the entire "
                   "iterable explicitly.");
             }
             return it.ConsumeValueOrDie();
           })
      .def(
          "query",
          [](SamReader& self, const nucleus::RangeStruct& region) {
            auto it = self.Query(region);
            if (!it.ok()) {
              throw py::value_error(it.status().ToString());
            }
            if (it.ValueOrDie() == nullptr) {
              throw py::value_error(
                  "Cannot create concurrent iterator on SamReader. Another "
                  "iterator is still active. Try wrapping your call to the "
                  "iterator in a `with` block or materializing the entire "
                  "iterable explicitly.");
            }
            return it.ConsumeValueOrDie();
          },
          py::arg("region"))
      .def(
          "query",
          [](SamReader& self, const nucleus::genomics::v1::Range& region) {
            auto it = self.Query(region);
            if (!it.ok()) {
              throw py::value_error(it.status().ToString());
            }
            if (it.ValueOrDie() == nullptr) {
              throw py::value_error(
                  "Cannot create concurrent iterator on SamReader. Another "
                  "iterator is still active. Try wrapping your call to the "
                  "iterator in a `with` block or materializing the entire "
                  "iterable explicitly.");
            }
            return it.ConsumeValueOrDie();
          },
          py::arg("region"))
      .def_property_readonly("header", &SamReader::Header)
      .def("__enter__", [](py::object self) { return self; })
      .def("__exit__", [](SamReader& self, py::args) { return self.Close(); });

  py::classh<SamIterable>(m, "SamIterable")
      .def("__iter__", [](py::object self) { return self; })
      .def("__next__",
           [](SamIterable& self) {
             ReadStruct record;
             StatusOr<bool> status = self.Next(&record);
             if (!status.ok()) {
               throw py::value_error(status.status().ToString());
             }
             if (!status.ValueOrDie()) {
               throw py::stop_iteration();
             }
             return record;
           })
      .def("Release", &SamIterable::Release)
      .def("__enter__", [](py::object self) { return self; })
      .def("__exit__",
           [](SamIterable& self, py::args) { return self.PythonExit(); });

  m.def(
      "parse_sam_header",
      [](const string& reads_path) { return ParseSamHeader(reads_path); },
      py::arg("reads_path"));
}
