// Python bindings for η-series packets (cpp/eta/packet.hpp) and the MZV-layer controls
// (runtime weight cap, table-build policy, statistics, regularised reduction).
#include <memory>

#include <nanobind/nanobind.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "core/deadline.hpp"
#include "eta/packet.hpp"
#include "mzv/reduce.hpp"
#include "mzv/svmzv.hpp"

namespace nb = nanobind;
using namespace wolfsymb;

namespace {

using Release = nb::call_guard<InterruptScope, nb::gil_scoped_release>;

struct Ring {
    std::shared_ptr<ZetaRing> R;
};

// A series bound to its ring.
struct Packet {
    std::shared_ptr<ZetaRing> R;
    ZSeries s;
};

Packet same_ring(const Packet& a, const Packet& b) {
    if (a.R != b.R) throw UnsupportedDomainError("eta packets of different rings cannot be combined");
    return b;
}

template <class F>
Packet run(const std::shared_ptr<ZetaRing>& R, F&& f) {
    ZSeries s;
    {
        nb::gil_scoped_release release;
        InterruptScope interruptible;
        s = f();
    }
    return Packet{R, std::move(s)};
}

}  // namespace

void bind_eta_packet(nb::module_& m) {
    nb::class_<Ring>(m, "ZetaRing")
        .def("__init__", [](Ring* self, Context* ctx, const std::string& even_basis) {
            new (self) Ring{std::make_shared<ZetaRing>(ctx, even_basis)};
        }, nb::arg("ctx"), nb::arg("even_basis") = "pi")
        .def_prop_ro("atom_count", [](const Ring& r) { return r.R->atom_count(); })
        .def("eta", [](const Ring& r, const std::vector<int>& w, long m, long order, int max_weight, bool reduce) {
            auto R = r.R;
            return run(R, [&] {
                return reduce ? eta_series_reduced(*R, w, m, order, max_weight) : eta_series(*R, w, m, order, max_weight);
            });
        }, nb::arg("word"), nb::arg("shift"), nb::arg("order"), nb::arg("max_weight") = -1, nb::arg("reduce") = false)
        .def("laurent", [](const Ring& r, const Expr& e, const Expr& u, long order, int max_weight, bool reduce) {
            auto R = r.R;
            return run(R, [&] { return eta_laurent(*R, e, u, order, max_weight, reduce); });
        }, nb::arg("expr"), nb::arg("u"), nb::arg("order"), nb::arg("max_weight") = -1, nb::arg("reduce") = true)
        .def("from_coefficients", [](const Ring& r, long val, const std::vector<Expr>& coeffs) {
            auto R = r.R;
            return run(R, [&] {
                ZSeries s;
                s.val = val;
                for (const Expr& c : coeffs) s.c.push_back(R->from_expr(c));
                return s;
            });
        }, nb::arg("valuation"), nb::arg("coefficients"))
        .def("zhukovsky", [](const Ring& r, const std::vector<Packet>& f, long kmax, int max_weight) {
            for (auto& p : f)
                if (p.R != r.R) throw UnsupportedDomainError("zhukovsky: packets of a different ring");
            std::vector<ZSeries> in, out;
            for (auto& p : f) in.push_back(p.s);
            {
                nb::gil_scoped_release release;
                InterruptScope interruptible;
                out = zseries::zhukovsky(*r.R, in, kmax, max_weight);
            }
            std::vector<Packet> res;
            for (auto& s : out) res.push_back(Packet{r.R, std::move(s)});
            return res;
        }, nb::arg("series"), nb::arg("kmax"), nb::arg("max_weight") = -1);

    nb::class_<Packet>(m, "EtaPacket")
        .def_prop_ro("valuation", [](const Packet& p) { return p.s.val; })
        .def_prop_ro("end", [](const Packet& p) { return p.s.end(); })
        .def("coefficients", [](const Packet& p) {
            std::vector<Expr> out;
            nb::gil_scoped_release release;
            for (auto& c : p.s.c) out.push_back(p.R->to_expr(c));
            return out;
        })
        .def("coefficient", [](const Packet& p, long k) { return p.R->to_expr(p.s.at(k)); })
        .def("max_weight", [](const Packet& p) {
            int w = -1;
            for (auto& c : p.s.c) w = std::max(w, p.R->poly_weight(c));
            return w;
        })
        .def("terms", [](const Packet& p) {
            size_t n = 0;
            for (auto& c : p.s.c) n += c.size();
            return n;
        })
        .def("add", [](const Packet& a, const Packet& b, const Expr& cb) {
            same_ring(a, b);
            Num c = num_of(cb);
            return run(a.R, [&] { return zseries::add(a.s, b.s, c); });
        }, nb::arg("other"), nb::arg("scale"))
        .def("mul", [](const Packet& a, const Packet& b, int max_weight) {
            same_ring(a, b);
            return run(a.R, [&] { return zseries::mul(*a.R, a.s, b.s, max_weight); });
        }, nb::arg("other"), nb::arg("max_weight") = -1)
        .def("scale", [](const Packet& a, const Expr& c, int max_weight) {
            return run(a.R, [&] { return zseries::scale(*a.R, a.s, a.R->from_expr(c), max_weight); });
        }, nb::arg("c"), nb::arg("max_weight") = -1)
        .def("inv", [](const Packet& a, int max_weight) {
            return run(a.R, [&] { return zseries::inv(*a.R, a.s, max_weight); });
        }, nb::arg("max_weight") = -1)
        .def("pow", [](const Packet& a, long n, int max_weight) {
            return run(a.R, [&] { return zseries::pow(*a.R, a.s, n, max_weight); });
        }, nb::arg("n"), nb::arg("max_weight") = -1)
        .def("log", [](const Packet& a, int max_weight) {
            return run(a.R, [&] { return zseries::log(*a.R, a.s, max_weight); });
        }, nb::arg("max_weight") = -1)
        .def("exp", [](const Packet& a, int max_weight) {
            return run(a.R, [&] { return zseries::exp(*a.R, a.s, max_weight); });
        }, nb::arg("max_weight") = -1)
        .def("truncate", [](const Packet& a, long end) { return Packet{a.R, zseries::truncate(a.s, end)}; })
        .def("shift_valuation", [](const Packet& a, long by) {  // multiply by u^by
            Packet p{a.R, a.s};
            p.s.val += by;
            return p;
        })
        .def("weight_filter", [](const Packet& a, int max_weight) {
            return run(a.R, [&] { return zseries::weight_filter(*a.R, a.s, max_weight); });
        })
        .def("reduce", [](const Packet& a) {
            return run(a.R, [&] { return zseries::reduce(*a.R, a.s); });
        });

    m.def("eta_depth_plan", [](const Expr& e, const Expr& u, long order, int max_weight) {
        EtaPlan p;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            p = eta_depth_plan(e, u, order, max_weight);
        }
        std::vector<std::tuple<std::vector<int>, long, long, long, long, bool>> rows;
        for (auto& en : p.entries) rows.emplace_back(en.word, en.shift, en.order, en.valuation, en.weight, en.weight_capped);
        return nb::make_tuple(rows, p.exact, p.max_weight_needed);
    }, nb::arg("expr"), nb::arg("u"), nb::arg("order"), nb::arg("max_weight") = -1);
    m.def("eta_valuation", &eta_valuation);
    m.def("eta_series_check", [](const Packet& p, const std::vector<int>& w, long m, long digits) {
        nb::gil_scoped_release release;
        InterruptScope interruptible;
        return eta_series_check(*p.R, p.s, w, m, digits);
    }, nb::arg("packet"), nb::arg("word"), nb::arg("shift"), nb::arg("digits") = 30);
    m.def("zeta_reduce_check", &zeta_reduce_check, nb::arg("words"), nb::arg("digits") = 30, Release());

    // ---------------------------------------------------------------- MZV-layer controls
    m.def("zeta_max_weight", &zeta_max_weight);
    m.def("set_zeta_max_weight", &set_zeta_max_weight);
    m.def("set_zeta_table_builds", &set_zeta_table_builds);
    m.def("zeta_table_builds", &zeta_table_builds);
    m.def("zeta_tables_cached", &zeta_tables_cached);
    m.def("zeta_table_path", &zeta_table_path);
    m.def("zeta_stats", &zeta_stats);
    m.def("zeta_stats_reset", &zeta_stats_reset);
    m.def("zeta_stats_count", &zeta_stats_count, nb::arg("key"), nb::arg("by") = 1.0);
    m.def("zeta_regularize", [](const std::vector<int>& w, const std::string& scheme) {
        std::vector<std::vector<std::pair<std::vector<int>, Expr>>> out;
        Context* ctx = Context::default_context();
        for (auto& part : zeta_regularize(w, scheme)) {
            out.emplace_back();
            for (auto& [y, v] : part) out.back().push_back({y, number(ctx, v)});
        }
        return out;
    });
    // ---------------------------------------------------------------- single-valued and motivic MZVs
    m.def("zeta_sv_value", [](Context* ctx, const std::vector<int>& w, const std::string& even_basis) {
        nb::gil_scoped_release release;
        InterruptScope interruptible;
        return zeta_sv_value(ctx, w, even_basis);
    }, nb::arg("ctx"), nb::arg("word"), nb::arg("even_basis") = "pi");
    m.def("zeta_sv_call", &zeta_sv_call);
    m.def("zeta_sv_expand", &zeta_sv_expand, nb::arg("e"), nb::arg("even_basis") = "pi", Release());
    m.def("to_zeta_sv", &to_zeta_sv, Release());
    m.def("is_single_valued", &is_single_valued, Release());
    m.def("zeta_sv_generators", &zeta_sv_generators, Release());
    m.def("zeta_coaction", &zeta_coaction, Release());
    m.def("zeta_derivative", &zeta_derivative, Release());
    m.def("zeta_f_alphabet", &zeta_f_alphabet_expr, Release());
    m.def("from_f_alphabet", &from_f_alphabet, Release());
    m.def("zeta_reduce_regularized", &zeta_reduce_regularized, nb::arg("e"), nb::arg("scheme"), nb::arg("T"),
          nb::arg("even_basis") = "pi", Release());
}
