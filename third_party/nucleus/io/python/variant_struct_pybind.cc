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

#include "absl/container/flat_hash_map.h"
#include "absl/container/flat_hash_set.h"
#include "absl/strings/numbers.h"
#include "absl/strings/str_cat.h"
#include "absl/strings/string_view.h"
#include "third_party/nucleus/io/variant_struct.h"
#include "third_party/nucleus/protos/variants.pb.h"
#include "pybind11/operators.h"
#include "pybind11/pytypes.h"
#include "pybind11/stl.h"
#include "pybind11_abseil/absl_casters.h"

namespace py = pybind11;

namespace {

std::vector<std::string> PyInfoValueToStringVector(py::handle value) {
  auto convert_one = [](py::handle h) -> std::string {
    if (py::isinstance<py::bool_>(h)) {
      return h.cast<bool>() ? "true" : "false";
    }
    return py::str(h).cast<std::string>();
  };
  if (py::isinstance<py::list>(value) || py::isinstance<py::tuple>(value)) {
    std::vector<std::string> out;
    for (py::handle item : value) {
      out.push_back(convert_one(item));
    }
    return out;
  }
  return {convert_one(value)};
}

py::object StringToPyInfoScalar(const std::string& val_str) {
  if (val_str == "true" || val_str == "True") {
    return py::bool_(true);
  }
  if (val_str == "false" || val_str == "False") {
    return py::bool_(false);
  }
  int64_t int_val = 0;
  if (absl::SimpleAtoi(val_str, &int_val)) {
    return py::int_(int_val);
  }
  double double_val = 0.0;
  if (absl::SimpleAtod(val_str, &double_val)) {
    return py::float_(double_val);
  }
  return py::str(val_str);
}

bool IsMultiValueInfoField(absl::string_view key) {
  static const auto* const kMultiValueFields =
      new absl::flat_hash_set<std::string>{
          "AC",     "AD",         "ADF",   "ADR", "AD_HP1", "AD_HP2", "AF",
          "ALT_PS", "ALT_PS_EXT", "CIGAR", "EC",  "GL",     "GP",     "HQ",
          "MD",     "MF",         "NAD",   "PL",  "SB",     "VAF",
      };
  return kMultiValueFields->contains(key);
}

py::object StringVectorToPyInfoValue(absl::string_view key,
                                     const std::vector<std::string>& vec) {
  if (vec.size() == 1 && !IsMultiValueInfoField(key)) {
    return StringToPyInfoScalar(vec[0]);
  }
  py::list out;
  for (const std::string& s : vec) {
    out.append(StringToPyInfoScalar(s));
  }
  return out;
}

}  // namespace

PYBIND11_MODULE(variant_struct, m) {
  m.doc() =
      "VariantStruct & VariantCallStruct: native C++ variant representations "
      "for zero-copy pybind";

  // VariantCallStruct binding
  py::class_<nucleus::VariantCallStruct,
             std::shared_ptr<nucleus::VariantCallStruct>>(m,
                                                          "VariantCallStruct")
      .def(py::init<>())
      .def(
          py::init([](std::string call_set_name, std::vector<int> genotype,
                      bool is_phased, std::vector<double> genotype_likelihood,
                      absl::flat_hash_map<std::string, std::vector<std::string>>
                          info) {
            auto c = std::make_shared<nucleus::VariantCallStruct>();
            c->call_set_name = std::move(call_set_name);
            c->genotype = std::move(genotype);
            c->is_phased = is_phased;
            c->genotype_likelihood = std::move(genotype_likelihood);
            c->info = std::move(info);
            return c;
          }),
          py::arg("call_set_name") = "",
          py::arg("genotype") = std::vector<int>(),
          py::arg("is_phased") = false,
          py::arg("genotype_likelihood") = std::vector<double>(),
          py::arg("info") =
              absl::flat_hash_map<std::string, std::vector<std::string>>())
      .def_readwrite("call_set_name",
                     &nucleus::VariantCallStruct::call_set_name)
      .def_readwrite("genotype", &nucleus::VariantCallStruct::genotype)
      .def_readwrite("is_phased", &nucleus::VariantCallStruct::is_phased)
      .def_readwrite("genotype_likelihood",
                     &nucleus::VariantCallStruct::genotype_likelihood)
      .def_readwrite("info", &nucleus::VariantCallStruct::info)
      .def("add_genotype", [](nucleus::VariantCallStruct& self,
                              int gt) { self.genotype.push_back(gt); })
      .def("clear_info", [](nucleus::VariantCallStruct& self,
                            const std::string& key) { self.info.erase(key); })
      .def(
          "get_info",
          [](const nucleus::VariantCallStruct& self, const std::string& key,
             py::object default_val) -> py::object {
            auto it = self.info.find(key);
            if (it == self.info.end()) {
              return default_val;
            }
            return StringVectorToPyInfoValue(key, it->second);
          },
          py::arg("key"), py::arg("default") = py::none())
      .def("set_info",
           [](nucleus::VariantCallStruct& self, const std::string& key,
              py::handle value) {
             self.info[key] = PyInfoValueToStringVector(value);
           })
      .def(
          "add_info_value",
          [](nucleus::VariantCallStruct& self, const std::string& key,
             std::string value) { self.info[key].push_back(std::move(value)); })
      .def("CopyFrom",
           [](nucleus::VariantCallStruct& self,
              const nucleus::VariantCallStruct& other) { self = other; })
      .def("Clear",
           [](nucleus::VariantCallStruct& self) {
             self = nucleus::VariantCallStruct();
           })
      .def(py::pickle(
          [](const nucleus::VariantCallStruct& self) {
            return py::make_tuple(self.call_set_name, self.genotype,
                                  self.is_phased, self.genotype_likelihood,
                                  self.info);
          },
          [](py::tuple t) {
            if (t.size() != 5) {
              throw std::runtime_error("Invalid state for VariantCallStruct!");
            }
            auto c = std::make_shared<nucleus::VariantCallStruct>();
            c->call_set_name = t[0].cast<std::string>();
            c->genotype = t[1].cast<std::vector<int>>();
            c->is_phased = t[2].cast<bool>();
            c->genotype_likelihood = t[3].cast<std::vector<double>>();
            c->info = t[4].cast<
                absl::flat_hash_map<std::string, std::vector<std::string>>>();
            return c;
          }))
      .def(py::self == py::self)
      .def(py::self != py::self)
      .def("__repr__",
           [](const nucleus::VariantCallStruct& self) {
             return absl::StrCat(
                 "VariantCall(call_set_name='", self.call_set_name,
                 "', is_phased=", (self.is_phased ? "True" : "False"), ")");
           })
      .def("to_proto",
           [](const nucleus::VariantCallStruct& self) {
             nucleus::genomics::v1::VariantCall proto = self.ToProto();
             std::string s;
             proto.SerializeToString(&s);
             py::object py_module = py::module_::import(
                 "third_party.nucleus.protos.variants_pb2");
             py::object proto_cls = py_module.attr("VariantCall");
             py::object out = proto_cls();
             if (!out.attr("ParseFromString")(py::bytes(s))) {
               throw std::runtime_error("Failed to parse VariantCall proto");
             }
             return out;
           })
      .def_static("from_proto", [](py::object py_proto) {
        std::string s =
            py_proto.attr("SerializeToString")().cast<std::string>();
        nucleus::genomics::v1::VariantCall proto;
        if (!proto.ParseFromString(s)) {
          throw std::runtime_error("Failed to parse VariantCall proto");
        }
        return nucleus::ProtoToVariantCallStruct(proto);
      });

  // VariantStruct binding
  py::class_<nucleus::VariantStruct, std::shared_ptr<nucleus::VariantStruct>>(
      m, "VariantStruct")
      .def(py::init<>())
      .def(
          py::init([](std::string reference_name, int64_t start, int64_t end,
                      std::string reference_bases,
                      std::vector<std::string> alternate_bases,
                      std::vector<std::string> alternate_bases_rejected,
                      std::vector<std::string> names,
                      std::vector<std::string> filters, double quality,
                      absl::flat_hash_map<std::string, std::vector<std::string>>
                          info,
                      std::vector<nucleus::VariantCallStruct> calls) {
            auto v = std::make_shared<nucleus::VariantStruct>();
            v->reference_name = std::move(reference_name);
            v->start = start;
            v->end = end;
            v->reference_bases = std::move(reference_bases);
            v->alternate_bases = std::move(alternate_bases);
            v->alternate_bases_rejected = std::move(alternate_bases_rejected);
            v->names = std::move(names);
            v->filters = std::move(filters);
            v->quality = quality;
            v->info = std::move(info);
            v->calls = std::move(calls);
            return v;
          }),
          py::arg("reference_name") = "", py::arg("start") = 0,
          py::arg("end") = 0, py::arg("reference_bases") = "",
          py::arg("alternate_bases") = std::vector<std::string>(),
          py::arg("alternate_bases_rejected") = std::vector<std::string>(),
          py::arg("names") = std::vector<std::string>(),
          py::arg("filters") = std::vector<std::string>(),
          py::arg("quality") = -1.0,
          py::arg("info") =
              absl::flat_hash_map<std::string, std::vector<std::string>>(),
          py::arg("calls") = std::vector<nucleus::VariantCallStruct>())
      .def_readwrite("reference_name", &nucleus::VariantStruct::reference_name)
      .def_readwrite("start", &nucleus::VariantStruct::start)
      .def_readwrite("end", &nucleus::VariantStruct::end)
      .def_readwrite("reference_bases",
                     &nucleus::VariantStruct::reference_bases)
      .def_readwrite("alternate_bases",
                     &nucleus::VariantStruct::alternate_bases)
      .def_readwrite("alternate_bases_rejected",
                     &nucleus::VariantStruct::alternate_bases_rejected)
      .def_readwrite("names", &nucleus::VariantStruct::names)
      .def_readwrite("filters", &nucleus::VariantStruct::filters)
      // Alias `filter` property to `filters` for protobuf compatibility.
      .def_property(
          "filter",
          [](const nucleus::VariantStruct& self) { return self.filters; },
          [](nucleus::VariantStruct& self, std::vector<std::string> val) {
            self.filters = std::move(val);
          })
      .def_readwrite("quality", &nucleus::VariantStruct::quality)
      .def_readwrite("info", &nucleus::VariantStruct::info)
      .def_readwrite("calls", &nucleus::VariantStruct::calls)
      .def("add_alternate_base",
           [](nucleus::VariantStruct& self, std::string alt) {
             self.alternate_bases.push_back(std::move(alt));
           })
      .def("add_filter",
           [](nucleus::VariantStruct& self, std::string filter) {
             self.filters.push_back(std::move(filter));
           })
      .def("add_name",
           [](nucleus::VariantStruct& self, std::string name) {
             self.names.push_back(std::move(name));
           })
      .def("add_call",
           [](nucleus::VariantStruct& self, nucleus::VariantCallStruct call) {
             self.calls.push_back(std::move(call));
           })
      .def("clear_info", [](nucleus::VariantStruct& self,
                            const std::string& key) { self.info.erase(key); })
      .def(
          "get_info",
          [](const nucleus::VariantStruct& self, const std::string& key,
             py::object default_val) -> py::object {
            auto it = self.info.find(key);
            if (it == self.info.end()) {
              return default_val;
            }
            return StringVectorToPyInfoValue(key, it->second);
          },
          py::arg("key"), py::arg("default") = py::none())
      .def("set_info",
           [](nucleus::VariantStruct& self, const std::string& key,
              py::handle value) {
             self.info[key] = PyInfoValueToStringVector(value);
           })
      .def(
          "add_info_value",
          [](nucleus::VariantStruct& self, const std::string& key,
             std::string value) { self.info[key].push_back(std::move(value)); })
      .def("CopyFrom",
           [](nucleus::VariantStruct& self,
              const nucleus::VariantStruct& other) { self = other; })
      .def(
          "Clear",
          [](nucleus::VariantStruct& self) { self = nucleus::VariantStruct(); })
      .def(py::pickle(
          [](const nucleus::VariantStruct& self) {
            return py::make_tuple(
                self.reference_name, self.start, self.end, self.reference_bases,
                self.alternate_bases, self.alternate_bases_rejected, self.names,
                self.filters, self.quality, self.info, self.calls);
          },
          [](py::tuple t) {
            if (t.size() != 11) {
              throw std::runtime_error("Invalid state for VariantStruct!");
            }
            auto v = std::make_shared<nucleus::VariantStruct>();
            v->reference_name = t[0].cast<std::string>();
            v->start = t[1].cast<int64_t>();
            v->end = t[2].cast<int64_t>();
            v->reference_bases = t[3].cast<std::string>();
            v->alternate_bases = t[4].cast<std::vector<std::string>>();
            v->alternate_bases_rejected = t[5].cast<std::vector<std::string>>();
            v->names = t[6].cast<std::vector<std::string>>();
            v->filters = t[7].cast<std::vector<std::string>>();
            v->quality = t[8].cast<double>();
            v->info = t[9].cast<
                absl::flat_hash_map<std::string, std::vector<std::string>>>();
            v->calls = t[10].cast<std::vector<nucleus::VariantCallStruct>>();
            return v;
          }))
      .def("range", &nucleus::VariantStruct::Range)
      .def(py::self == py::self)
      .def(py::self != py::self)
      .def("__repr__",
           [](const nucleus::VariantStruct& self) {
             return absl::StrCat("Variant(reference_name='",
                                 self.reference_name, "', start=", self.start,
                                 ", end=", self.end, ", reference_bases='",
                                 self.reference_bases, "')");
           })
      .def("to_proto",
           [](const nucleus::VariantStruct& self) {
             nucleus::genomics::v1::Variant proto = self.ToProto();
             std::string s;
             proto.SerializeToString(&s);
             py::object py_module = py::module_::import(
                 "third_party.nucleus.protos.variants_pb2");
             py::object proto_cls = py_module.attr("Variant");
             py::object out = proto_cls();
             if (!out.attr("ParseFromString")(py::bytes(s))) {
               throw std::runtime_error("Failed to parse Variant proto");
             }
             return out;
           })
      .def_static("from_proto", [](py::object py_proto) {
        std::string s =
            py_proto.attr("SerializeToString")().cast<std::string>();
        nucleus::genomics::v1::Variant proto;
        if (!proto.ParseFromString(s)) {
          throw std::runtime_error("Failed to parse Variant proto");
        }
        return nucleus::ProtoToVariantStruct(proto);
      });

  m.def("VariantCallStructFromProto", [](py::object py_proto) {
    std::string s = py_proto.attr("SerializeToString")().cast<std::string>();
    nucleus::genomics::v1::VariantCall proto;
    if (!proto.ParseFromString(s)) {
      throw std::runtime_error("Failed to parse VariantCall proto");
    }
    return nucleus::ProtoToVariantCallStruct(proto);
  });

  m.def("VariantCallStructToProto",
        [](py::object py_proto, const nucleus::VariantCallStruct& call_struct) {
          nucleus::genomics::v1::VariantCall proto = call_struct.ToProto();
          std::string s;
          proto.SerializeToString(&s);
          if (!py_proto.attr("ParseFromString")(py::bytes(s))) {
            throw std::runtime_error("Failed to parse VariantCall proto");
          }
        });

  m.def("VariantStructFromProto", [](py::object py_proto) {
    std::string s = py_proto.attr("SerializeToString")().cast<std::string>();
    nucleus::genomics::v1::Variant proto;
    if (!proto.ParseFromString(s)) {
      throw std::runtime_error("Failed to parse Variant proto");
    }
    return nucleus::ProtoToVariantStruct(proto);
  });

  m.def("VariantStructToProto",
        [](py::object py_proto, const nucleus::VariantStruct& variant_struct) {
          nucleus::genomics::v1::Variant proto = variant_struct.ToProto();
          std::string s;
          proto.SerializeToString(&s);
          if (!py_proto.attr("ParseFromString")(py::bytes(s))) {
            throw std::runtime_error("Failed to parse Variant proto");
          }
        });
}
