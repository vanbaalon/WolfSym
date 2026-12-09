// Python bindings for the hep-th tools: IBP reduction (cpp/ibp), and later symbols, intersection numbers and
// Feynman-integral differential equations.
#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "core/deadline.hpp"
#include "ibp/ibp.hpp"
#include "symbols/symbol.hpp"
#include "intersection/intersection.hpp"

namespace nb = nanobind;
using namespace wolfsymb;

void bind_hep(nb::module_& m) {
    m.def("ibp_reduce", [](const std::vector<Expr>& loop, const std::vector<Expr>& external, const std::vector<Expr>& props,
                           const std::vector<std::tuple<int, int, Expr>>& kin, const std::vector<std::vector<int>>& targets,
                           const Expr& d, int max_dots, int max_numerator, int threads) {
        ibp::FamilySpec f{loop, external, props, kin};
        ibp::Options o;
        o.max_dots = max_dots;
        o.max_numerator = max_numerator;
        o.threads = threads;
        ibp::Reduction r;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            r = ibp::reduce(f, targets, d, o);
        }
        nb::dict stats;
        stats["equations"] = r.equations;
        stats["selected"] = r.selected;
        stats["integrals"] = r.integrals;
        stats["samples"] = r.samples;
        stats["primes"] = r.primes;
        stats["symmetry_relations"] = r.symmetry_relations;
        return nb::make_tuple(r.masters, r.coefficients, r.zero_sectors, stats);
    }, nb::arg("loop"), nb::arg("external"), nb::arg("propagators"), nb::arg("kinematics"), nb::arg("targets"),
       nb::arg("d"), nb::arg("max_dots") = -1, nb::arg("max_numerator") = -1, nb::arg("threads") = 0);
    m.def("ibp_sector_is_zero", [](const std::vector<Expr>& loop, const std::vector<Expr>& external,
                                   const std::vector<Expr>& props, const std::vector<std::tuple<int, int, Expr>>& kin,
                                   unsigned mask) {
        return ibp::sector_is_zero(ibp::FamilySpec{loop, external, props, kin}, mask);
    });
    m.def("ibp_symanzik", [](const std::vector<Expr>& loop, const std::vector<Expr>& external, const std::vector<Expr>& props,
                             const std::vector<std::tuple<int, int, Expr>>& kin, const std::vector<Expr>& x) {
        return ibp::symanzik(ibp::FamilySpec{loop, external, props, kin}, x);
    });

    // ---------------------------------------------------------------- symbols
    using Release = nb::call_guard<InterruptScope, nb::gil_scoped_release>;
    m.def("symbol_of", &symbols::symbol_of, nb::arg("e"), nb::arg("keep_constants") = false, Release());
    m.def("symbol_alphabet", &symbols::alphabet, Release());
    m.def("symbol_integrability_failures", &symbols::integrability_failures, Release());
    m.def("symbol_derivative", &symbols::symbol_derivative, Release());
    m.def("symbol_last_entries", &symbols::last_entries, Release());
    m.def("symbol_shuffle", &symbols::symbol_shuffle, Release());
    m.def("symbol_integrable_dimensions", &symbols::integrable_dimensions, nb::arg("letters"), nb::arg("max_weight"),
          nb::arg("first_entries") = std::vector<Expr>{}, Release());

    // ---------------------------------------------------------------- intersection numbers
    m.def("twisted_dlog", &intersection::dlog_twist, Release());
    m.def("intersection_number", &intersection::intersection_number, Release());
    m.def("intersection_matrix", &intersection::intersection_matrix, Release());
    m.def("intersection_decompose", &intersection::decompose, Release());
    m.def("intersection_connection", &intersection::connection_matrix, Release());
    m.def("intersection_critical_points", &intersection::critical_points, Release());
}
