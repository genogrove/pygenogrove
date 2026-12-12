/*
 * Binding for gdt::numeric — a simple integer point key type.
 * Mirrors genogrove/include/genogrove/data_type/numeric.hpp.
 *
 * Point semantics (not a range): overlap is exact equality, aggregate is max.
 * Useful for non-genomic B+ tree use (ids, timestamps, …). Pairs with
 * NumericGrove / NumericKey / NumericQueryResult.
 */
#pragma once

#include <pybind11/pybind11.h>
#include <pybind11/operators.h>

#include <functional>
#include <string>

#include <genogrove/data_type/numeric.hpp>

namespace py = pybind11;
namespace gdt = genogrove::data_type;

inline void bind_numeric(py::module_& m) {
    py::class_<gdt::numeric>(m, "Numeric", R"pbdoc(
        A simple integer point key: wraps a single 32-bit int value (not a range).

        Overlap is exact equality (numeric(5) overlaps numeric(5) only), so a
        NumericGrove behaves as a B+ tree for point lookups. Ordering is by the
        integer value.

        Parameters
        ----------
        value : int
            The wrapped integer value, in -2**31 .. 2**31-1. Defaults to INT_MIN
            (the aggregation sentinel) when omitted.

        Raises
        ------
        TypeError
            If `value` is outside the 32-bit range (e.g. millisecond epoch
            timestamps do not fit).
    )pbdoc")
        .def(py::init<>())
        .def(py::init<int>(), py::arg("value"))
        .def_property_readonly("value", &gdt::numeric::get_value,
                               "The wrapped integer value (read-only — see set_value)")
        .def("set_value", &gdt::numeric::set_value, py::arg("value"),
             R"pbdoc(
                 Set the integer value (32-bit; out-of-range raises TypeError).

                 Do NOT call this on a Numeric already inserted into a Grove —
                 the value participates in B+ tree ordering, so mutating a stored
                 key silently corrupts it. Use only on values not yet inserted
                 (e.g. queries you intend to reuse). The hash changes with the
                 value, so do not mutate a Numeric that is a dict key or in a
                 set.
             )pbdoc")
        .def("__str__", &gdt::numeric::to_string)
        .def("__repr__", [](const gdt::numeric& n) {
            return "Numeric(" + std::to_string(n.get_value()) + ")";
        })
        .def(py::self < py::self)
        .def(py::self > py::self)
        .def(py::self == py::self)
        .def("__le__", [](const gdt::numeric& a, const gdt::numeric& b) { return !(a > b); })
        .def("__ge__", [](const gdt::numeric& a, const gdt::numeric& b) { return !(a < b); })
        .def("__hash__", [](const gdt::numeric& n) { return std::hash<gdt::numeric>{}(n); })
        .def("__copy__", [](const gdt::numeric& n) { return n; })
        .def("__deepcopy__", [](const gdt::numeric& n, py::dict) { return n; },
             py::arg("memo"))
        .def(py::pickle(
            [](const gdt::numeric& n) { return py::make_tuple(n.get_value()); },
            [](py::tuple t) { return gdt::numeric(t[0].cast<int>()); }))
        .def_static("overlaps", &gdt::numeric::overlaps,
                    py::arg("a"), py::arg("b"),
                    "Check if two Numerics overlap — true iff they are equal.");
}