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
#include "third_party/nucleus/io/range_struct.h"
#if true  // Trick to stop tooling from moving the #include around.
// MUST appear before any standard headers are included.
#include <pybind11/pybind11.h>
#endif

#include <pybind11/stl.h>

#include "third_party/nucleus/core/python/type_caster_nucleus_status.h"
#include "third_party/nucleus/core/python/type_caster_nucleus_statusor.h"
#include "third_party/nucleus/io/reader_base.h"
#include "third_party/nucleus/io/reference.h"
#include "third_party/nucleus/util/python/type_caster_nucleus_proto_ptr.h"
#include "pybind11_protobuf/native_proto_caster.h"

namespace py = pybind11;

PYBIND11_MODULE(reference, m) {
  pybind11_protobuf::ImportNativeProtoCasters();
  using namespace ::nucleus;  // NOLINT

  py::classh<GenomeReference>(m, "GenomeReference")
      .def_property_readonly("contig_names", &GenomeReference::ContigNames)
      .def_property_readonly("contigs", &GenomeReference::Contigs)
      .def("contig", &GenomeReference::Contig, py::arg("chrom"))
      .def("bases",
           py::overload_cast<const RangeStruct&>(&GenomeReference::GetBases,
                                                 py::const_),
           py::arg("region"))
      .def("bases",
           py::overload_cast<const nucleus::genomics::v1::Range&>(
               &GenomeReference::GetBases, py::const_),
           py::arg("region"))
      .def("iterate",
           [](GenomeReference& self) {
             auto it = self.Iterate();
             if (!it.ok()) {
               throw py::value_error(it.status().ToString());
             }
             if (it.ValueOrDie() == nullptr) {
               throw py::value_error(
                   "Cannot create concurrent iterator on GenomeReference. "
                   "Another iterator is still active. Try wrapping your call "
                   "to the iterator in a `with` block or materializing the "
                   "entire iterable explicitly.");
             }
             return it.ConsumeValueOrDie();
           })
      .def("has_contig", &GenomeReference::HasContig, py::arg("contig_name"))
      .def("is_valid_interval",
           py::overload_cast<const RangeStruct&>(
               &GenomeReference::IsValidInterval, py::const_),
           py::arg("region"))
      .def("is_valid_interval",
           py::overload_cast<const nucleus::genomics::v1::Range&>(
               &GenomeReference::IsValidInterval, py::const_),
           py::arg("region"))
      .def("__enter__", [](py::object self) { return self; })
      .def("__exit__",
           [](GenomeReference& self, py::args) { return self.Close(); });

  py::classh<InMemoryFastaReader, GenomeReference>(m, "InMemoryFastaReader")
      .def_property_readonly("contig_names", &InMemoryFastaReader::ContigNames)
      .def_property_readonly("contigs", &InMemoryFastaReader::Contigs)
      .def("contig", &InMemoryFastaReader::Contig, py::arg("chrom"))
      .def_static("create", &InMemoryFastaReader::Create, py::arg("contigs"),
                  py::arg("seqs"))
      .def_property_readonly("reference_sequences",
                             &InMemoryFastaReader::ReferenceSequences)
      .def("__enter__", [](py::object self) { return self; })
      .def("__exit__",
           [](InMemoryFastaReader& self, py::args) { return self.Close(); });

  py::classh<IndexedFastaReader, GenomeReference>(m, "IndexedFastaReader")
      .def_property_readonly("contig_names", &IndexedFastaReader::ContigNames)
      .def_property_readonly("contigs", &IndexedFastaReader::Contigs)
      .def("contig", &IndexedFastaReader::Contig, py::arg("chrom"))
      .def_static(
          "from_file",
          py::overload_cast<const string&, const string&,
                            const nucleus::genomics::v1::FastaReaderOptions&,
                            int>(&IndexedFastaReader::FromFile),
          py::arg("fasta_path"), py::arg("fai_path"), py::arg("options"),
          py::arg("cache_size_bases") = INDEXED_FASTA_READER_DEFAULT_CACHE_SIZE)
      .def("__enter__", [](py::object self) { return self; })
      .def("__exit__",
           [](IndexedFastaReader& self, py::args) { return self.Close(); });

  py::classh<UnindexedFastaReader, GenomeReference>(m, "UnindexedFastaReader")
      .def_static("from_file", &UnindexedFastaReader::FromFile,
                  py::arg("fasta_path"))
      .def("__enter__", [](py::object self) { return self; })
      .def("__exit__",
           [](UnindexedFastaReader& self, py::args) { return self.Close(); });

  py::classh<GenomeReferenceRecordIterable>(m, "GenomeReferenceRecordIterable")
      .def("__iter__", [](py::object self) { return self; })
      .def("__next__",
           [](GenomeReferenceRecordIterable& self) {
             GenomeReferenceRecord record;
             StatusOr<bool> status = self.Next(&record);
             if (!status.ok()) {
               throw py::value_error(status.status().ToString());
             }
             if (!status.ValueOrDie()) {
               throw py::stop_iteration();
             }
             return record;
           })
      .def("Next",
           [](GenomeReferenceRecordIterable& self) {
             GenomeReferenceRecord record;
             auto cpp_result = self.Next(&record);
             return py::make_tuple(std::move(cpp_result), std::move(record));
           })
      .def("Release", &GenomeReferenceRecordIterable::Release)
      .def("__enter__", [](py::object self) { return self; })
      .def("__exit__", &GenomeReferenceRecordIterable::PythonExit);
}
