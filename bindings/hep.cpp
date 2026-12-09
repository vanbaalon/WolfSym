// Python bindings for the hep-th tools: IBP reduction (cpp/ibp), and later symbols, intersection numbers and
// Feynman-integral differential equations.
#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "core/deadline.hpp"
#include "ibp/ibp.hpp"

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
}
