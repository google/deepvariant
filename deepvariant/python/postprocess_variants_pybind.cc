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

#if true  // Trick to stop tooling from moving the #include around.
// MUST appear before any standard headers are included.
#include <pybind11/pybind11.h>
#endif

#include <pybind11/stl.h>

#include "deepvariant/postprocess_variants.h"
#include "third_party/nucleus/core/python/type_caster_nucleus_status.h"
#include "third_party/nucleus/core/python/type_caster_nucleus_statusor.h"
#include "third_party/nucleus/util/python/type_caster_nucleus_proto_ptr.h"
#include "pybind11_abseil/absl_casters.h"
#include "pybind11_protobuf/native_proto_caster.h"

namespace py = pybind11;

PYBIND11_MODULE(postprocess_variants, m) {
  pybind11_protobuf::ImportNativeProtoCasters();
  using namespace ::learning::genomics::deepvariant;  // NOLINT

  m.def("process_single_sites_tfrecords", &ProcessSingleSiteCallTfRecords,
        py::arg("contigs"), py::arg("tfrecord_paths"),
        py::arg("output_tfrecord_path"), py::arg("partitions"),
        py::call_guard<py::gil_scoped_release>());

  m.def("route_single_site_tfrecords", &RouteSingleSiteCallTfRecords,
        py::arg("tfrecord_paths"), py::arg("partitions"),
        py::arg("output_tfrecord_paths"),
        py::call_guard<py::gil_scoped_release>());

  m.def("route_variant_tfrecords", &RouteVariantTfRecords,
        py::arg("tfrecord_paths"), py::arg("partitions"),
        py::arg("output_tfrecord_paths"),
        py::call_guard<py::gil_scoped_release>());

  m.def("sort_variant_tfrecords", &SortVariantTfRecords, py::arg("contigs"),
        py::arg("tfrecord_paths"), py::arg("output_tfrecord_path"),
        py::arg("scratch_dir") = "",
        py::arg("max_variants_in_memory") = kDefaultMaxSortVariantsInMemory,
        py::arg("max_merge_fan_in") = kDefaultSortMergeFanIn,
        py::call_guard<py::gil_scoped_release>());

  m.def("stitch_phase_sets", &StitchPhaseSets, py::arg("tfrecord_paths"),
        py::arg("switches_output_path"), py::arg("output_tfrecord_paths"),
        py::call_guard<py::gil_scoped_release>());
}
