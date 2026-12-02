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
 */

#include <utility>

#include "absl/strings/string_view.h"
#include "third_party/nucleus/protos/range.pb.h"
#if true  // Trick to stop tooling from moving the #include around.
// MUST appear before any standard headers are included.
#include <pybind11/pybind11.h>
#endif

#include <pybind11/stl.h>

#include <memory>
#include <stdexcept>
#include <string>

#include "deepvariant/gbz_base/gbz_base_c_api.h"
#include "deepvariant/gbz_base/gbz_base_reader.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/util/python/type_caster_nucleus_proto_ptr.h"
#include "pybind11_protobuf/native_proto_caster.h"

namespace py = pybind11;

PYBIND11_MODULE(gbz_base_reader, m) {
  pybind11_protobuf::ImportNativeProtoCasters();
  using namespace ::learning::genomics::deepvariant;  // NOLINT
  using namespace ::nucleus;      // NOLINT

  // Import read_struct so pybind knows about ReadStruct.
  py::module_::import("third_party.nucleus.io.python.read_struct");

  m.def(
      "construct_db",
      [](const std::string& gbz_path, const std::string& db_path) {
        bool ok = gbz_base_construct(gbz_path.c_str(), db_path.c_str());
        if (!ok) {
          throw std::runtime_error("Failed to construct GBZ-base database.");
        }
        return true;
      },
      py::arg("gbz_path"), py::arg("db_path"),
      "Constructs a GBZ-base SQLite database from a GBZ file.");

  py::classh<GbzBaseReader>(
      m, "GbzBaseReader",
      "Reads haplotype paths from an indexed GBZ-base SQLite database.\n\n"
      "NOTE: Not thread-safe. A single GbzBaseReader instance must not be "
      "queried concurrently from multiple threads because the underlying "
      "SQLite connection is un-mutexed. Each thread must instantiate its own "
      "reader.")
      .def(py::init([](const std::string& db_path,
                       absl::string_view sample_name, int context,
                       absl::string_view chrom_prefix) {
             auto reader_or = GbzBaseReader::Create(
                 db_path, sample_name, context, chrom_prefix);
             if (!reader_or.ok()) {
               throw std::runtime_error(
                   std::string(reader_or.status().message()));
             }
             return std::move(reader_or).value();
           }),
           py::arg("db_path"), py::arg("sample_name"), py::arg("context"),
           py::arg("chrom_prefix") = "")
      .def("is_open", &GbzBaseReader::IsOpen)
      .def("close", &GbzBaseReader::Close)
      .def(
          "num_haplotypes",
          [](GbzBaseReader& self) {
            auto count_or = self.NumHaplotypes();
            if (!count_or.ok()) {
              throw std::runtime_error(
                  std::string(count_or.status().message()));
            }
            return count_or.value();
          },
          "Returns the number of non-reference haplotypes in the database.")
      .def(
          "num_samples",
          [](GbzBaseReader& self) {
            auto count_or = self.NumSamples();
            if (!count_or.ok()) {
              throw std::runtime_error(
                  std::string(count_or.status().message()));
            }
            return count_or.value();
          },
          "Returns the number of non-reference samples in the database.")
      .def("__enter__", [](py::object self) { return self; })
      .def("__exit__", [](GbzBaseReader& self, py::args) { self.Close(); })
      .def(
          "query",
          [](GbzBaseReader& self, const RangeStruct& region) {
            auto reads_or = self.QueryReadStruct(region);
            if (!reads_or.ok()) {
              throw std::runtime_error(
                  std::string(reads_or.status().message()));
            }
            return std::move(reads_or).value();
          },
          py::arg("region"), py::call_guard<py::gil_scoped_release>(),
          "Queries haplotype paths overlapping the specified RangeStruct.\n"
          "NOTE: Not thread-safe; do not share a reader across threads.")
      .def(
          "query",
          [](GbzBaseReader& self, const nucleus::genomics::v1::Range& region) {
            auto reads_or = self.QueryReadStruct(region);
            if (!reads_or.ok()) {
              throw std::runtime_error(
                  std::string(reads_or.status().message()));
            }
            return std::move(reads_or).value();
          },
          py::arg("region"), py::call_guard<py::gil_scoped_release>(),
          "Queries haplotype paths overlapping the specified Range proto.\n"
          "NOTE: Not thread-safe; do not share a reader across threads.");
}
