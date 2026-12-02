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

#include "deepvariant/allelecounter.h"
#if true  // Trick to stop tooling from moving the #include around.
// MUST appear before any standard headers are included.
#include <pybind11/pybind11.h>
#endif

#include <pybind11/stl.h>

#include <cstdint>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "deepvariant/protos/deepvariant.pb.h"
#include "deepvariant/variant_calling_multisample.h"
#include "absl/status/statusor.h"
#include "third_party/nucleus/core/python/type_caster_nucleus_status.h"
#include "third_party/nucleus/core/python/type_caster_nucleus_statusor.h"
#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/protos/variants.pb.h"
#include "third_party/nucleus/util/python/type_caster_nucleus_proto_ptr.h"
#include "pybind11_protobuf/native_proto_caster.h"

namespace py = pybind11;

PYBIND11_MODULE(variant_calling_multisample, m) {
  pybind11_protobuf::ImportNativeProtoCasters();
  py::module_::import(
      "deepvariant.python.deep_variant_call_struct");
  using namespace ::learning::genomics::deepvariant;  // NOLINT

  py::classh<multi_sample::VariantCaller>(m, "VariantCaller")
      .def(py::init<const VariantCallerOptions&>(), py::arg("options"))
      .def(
          "calls_from_allele_counts",
          [](multi_sample::VariantCaller& self,
             const std::unordered_map<std::string, AlleleCounter*>&
                 allele_counts_wrapper,
             const std::string& target_sample,
             const std::string& target_role = "") {
            auto cpp_result = self.CallsFromAlleleCounts(
                allele_counts_wrapper, target_sample, target_role);
            return cpp_result;
          },
          py::arg("allele_counts_wrapper"), py::arg("target_sample"),
          py::arg("target_role") = "")
      .def(
          "call_positions_from_allele_counts",
          [](multi_sample::VariantCaller& self,
             const std::unordered_map<std::string, AlleleCounter*>&
                 allele_counters,
             const std::string& target_sample,
             const std::string& target_role = "") {
            auto cpp_result = self.CallPositionsFromAlleleCounts(
                allele_counters, target_sample, target_role);
            return cpp_result;
          },
          py::arg("allele_counts_wrapper"), py::arg("target_sample"),
          py::arg("target_role") = "")
      .def(
          "set_par_regions",
          [](multi_sample::VariantCaller& self,
             const std::vector<std::tuple<std::string, int64_t, int64_t>>&
                 par_regions) {
            std::vector<nucleus::RangeStruct> ranges;
            ranges.reserve(par_regions.size());
            for (const auto& [chrom, start, end] : par_regions) {
              ranges.emplace_back(chrom, start, end);
            }
            self.SetParRegions(ranges);
          },
          py::arg("par_regions"))
      .def(
          "make_gvcfs",
          [](multi_sample::VariantCaller& self,
             const AlleleCounter& allele_counter, bool include_med_dp,
             int left_padding, int right_padding, bool use_cache_table,
             int max_cache_coverage) {
            absl::StatusOr<std::vector<nucleus::genomics::v1::Variant>> gvcfs =
                self.MakeGvcfs(allele_counter,
                               multi_sample::MakeGvcfsOptions{
                                   .include_med_dp = include_med_dp,
                                   .left_padding = left_padding,
                                   .right_padding = right_padding,
                                   .use_cache_table = use_cache_table,
                                   .max_cache_coverage = max_cache_coverage,
                               });
            if (!gvcfs.ok()) {
              throw py::value_error(gvcfs.status().ToString());
            }
            return std::move(*gvcfs);
          },
          py::arg("allele_counter"), py::arg("include_med_dp") = false,
          py::arg("left_padding") = 0, py::arg("right_padding") = 0,
          py::arg("use_cache_table") = true,
          py::arg("max_cache_coverage") = 100);
}
