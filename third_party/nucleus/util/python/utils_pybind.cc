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

#if true  // Trick to stop tooling from moving the #include around.
// MUST appear before any standard headers are included.
#include <pybind11/pybind11.h>

#include "third_party/nucleus/io/range_struct.h"
#include "third_party/nucleus/io/read_struct.h"
#include "third_party/nucleus/platform/types.h"
#include "third_party/nucleus/util/proto_ptr.h"
#endif

#include "third_party/nucleus/util/python/type_caster_nucleus_proto_ptr.h"
#include "third_party/nucleus/util/utils.h"

namespace py = pybind11;

PYBIND11_MODULE(utils, m) {
  using namespace ::nucleus;
  m.def(
      "read_end",
      static_cast<nucleus::int64 (*)(
          const nucleus::ConstProtoPtr<const ::nucleus::genomics::v1::Read>&)>(
          &ReadEndPython),
      py::arg("read"));
  m.def("read_end",
        static_cast<nucleus::int64 (*)(const nucleus::ReadStruct&)>(&ReadEnd),
        py::arg("read"));
  m.def("read_range",
        static_cast<void (*)(
            const nucleus::ConstProtoPtr<const ::nucleus::genomics::v1::Read>&,
            nucleus::EmptyProtoPtr<::nucleus::genomics::v1::Range>)>(
            &ReadRangePython),
        py::arg("read"), py::arg("range_pb"));
  m.def("read_range",
        static_cast<void (*)(
            const nucleus::ReadStruct&,
            nucleus::EmptyProtoPtr<::nucleus::genomics::v1::Range>)>(
            &ReadRangePython),
        py::arg("read"), py::arg("range_pb"));
  m.def(
      "read_overlaps_region",
      static_cast<bool (*)(
          const nucleus::ConstProtoPtr<const ::nucleus::genomics::v1::Read>&,
          const nucleus::ConstProtoPtr<const ::nucleus::genomics::v1::Range>)>(
          &ReadOverlapsRegionPython),
      py::arg("read"), py::arg("range_pb"));
  m.def(
      "read_overlaps_region",
      static_cast<bool (*)(
          const nucleus::ReadStruct&,
          const nucleus::ConstProtoPtr<const ::nucleus::genomics::v1::Range>)>(
          &ReadOverlapsRegionPython),
      py::arg("read"), py::arg("range_pb"));
  m.def(
      "read_overlaps_region",
      static_cast<bool (*)(
          const nucleus::ConstProtoPtr<const ::nucleus::genomics::v1::Read>&,
          const nucleus::RangeStruct&)>(
          [](const nucleus::ConstProtoPtr<const ::nucleus::genomics::v1::Read>&
                 read_wrapped,
             const nucleus::RangeStruct& range) {
            return ReadOverlapsRegion(*(read_wrapped.p_), range);
          }),
      py::arg("read"), py::arg("range"));
  m.def("read_overlaps_region",
        static_cast<bool (*)(const nucleus::ReadStruct&,
                             const nucleus::RangeStruct&)>(
            [](const nucleus::ReadStruct& read,
               const nucleus::RangeStruct& range) {
              return ReadOverlapsRegion(read, range);
            }),
        py::arg("read"), py::arg("range"));

  // For unit testing only.
  m.def("TestOnlyPassEmptyProtoPtrRead",
        [](EmptyProtoPtr<::nucleus::genomics::v1::Read> /*read_wrapped*/) {});
}
