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
#if true  // Trick to stop tooling from moving the #include around.
// MUST appear before any standard headers are included.
#include <pybind11/pybind11.h>
#endif

#include <pybind11/stl.h>

#include "third_party/nucleus/core/python/type_caster_nucleus_status.h"
#include "third_party/nucleus/core/python/type_caster_nucleus_statusor.h"
#include "third_party/nucleus/io/gff_reader.h"
#include "third_party/nucleus/util/python/type_caster_nucleus_proto_ptr.h"
#include "pybind11_protobuf/native_proto_caster.h"

namespace py = pybind11;

PYBIND11_MODULE(gff_reader, m) {
  pybind11_protobuf::ImportNativeProtoCasters();
  using namespace ::nucleus;  // NOLINT

  py::classh<GffReader>(m, "GffReader")
      .def_static("from_file", &GffReader::FromFile, py::arg("gffPath"),
                  py::arg("options"))
      .def("iterate",
           [](GffReader& self) {
             auto it = self.Iterate();
             if (!it.ok()) {
               throw py::value_error(it.status().ToString());
             }
             if (it.ValueOrDie() == nullptr) {
               throw py::value_error(
                   "Cannot create concurrent iterator on GffReader. Another "
                   "iterator is still active. Try wrapping your call to the "
                   "iterator in a `with` block or materializing the entire "
                   "iterable explicitly.");
             }
             return it.ConsumeValueOrDie();
           })
      .def("__enter__", [](py::object self) { return self; })
      .def("__exit__", [](GffReader& self, py::args) { return self.Close(); })
      .def_property_readonly("header", &GffReader::Header);

  py::classh<GffIterable>(m, "GffIterable")
      .def("__iter__", [](py::object self) { return self; })
      .def("__next__",
           [](GffIterable& self) {
             nucleus::genomics::v1::GffRecord record;
             StatusOr<bool> status = self.Next(&record);
             if (!status.ok()) {
               throw py::value_error(status.status().ToString());
             }
             if (!status.ValueOrDie()) {
               throw py::stop_iteration();
             }
             return record;
           })
      .def("Release", &GffIterable::Release)
      .def("__enter__", [](py::object self) { return self; })
      .def("__exit__", &GffIterable::PythonExit);
}
