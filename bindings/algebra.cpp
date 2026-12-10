// Python bindings for algebras with relations: quotient rings, noncommutative
// algebras and their elements, and weighted multivariate series.
#include <atomic>
#include <memory>

#include <nanobind/nanobind.h>

#include "core/deadline.hpp"
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "algebra/nc.hpp"
#include "algebra/quotient.hpp"
#include "poly/handle.hpp"
#include "groebner/api.hpp"
#include "linear/solve.hpp"
#include "linear/symbolic_matrix.hpp"
#include "codegen/codegen.hpp"
#include "eta/eta.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "numeric/eval.hpp"
#include "numeric/relation.hpp"
#include "numeric/lattice.hpp"
#include "numeric/roots.hpp"
#include "numeric/zero_test.hpp"
#include "poly/modular.hpp"
#include "series/series.hpp"

namespace nb = nanobind;
using namespace wolfsymb;

int wolfsymb_display_mode();  // module.cpp: 0 FacetIR surface, 1 Mathematica

namespace {

using Release = nb::call_guard<InterruptScope, nb::gil_scoped_release>;

Num order_num(const Expr& e) {
    if (!is_number(e) || !num_of(e).is_real()) throw UnsupportedDomainError("order must be a rational number");
    return num_of(e);
}

nb::object python_fraction(const Num& n) {
    nb::object Fr = nb::module_::import_("fractions").attr("Fraction");
    return Fr(nb::str(n.to_string().c_str()));
}

struct NCElement {
    std::shared_ptr<NCAlgebra> A;
    Terms t;
};

// A Python scalar or Expr as an expression in the algebra's context.
std::optional<Expr> scalar_of(nb::handle h, Context* ctx) {
    if (nb::isinstance<Expr>(h)) return nb::cast<Expr>(h);
    if (PyBool_Check(h.ptr())) return std::nullopt;
    if (PyLong_Check(h.ptr())) return number(ctx, Num::from_string(nb::cast<std::string>(nb::str(h))));
    nb::object Fr = nb::module_::import_("fractions").attr("Fraction");
    if (nb::isinstance(h, Fr)) {
        Expr p = number(ctx, Num::from_string(nb::cast<std::string>(nb::str(h.attr("numerator")))));
        Expr q = number(ctx, Num::from_string(nb::cast<std::string>(nb::str(h.attr("denominator")))));
        return div(p, q);
    }
    return std::nullopt;
}

std::optional<NCElement> operand(const NCElement& self, nb::handle h) {
    if (nb::isinstance<NCElement>(h)) {
        NCElement o = nb::cast<NCElement>(h);
        if (o.A != self.A) throw UnsupportedDomainError("elements of different algebras");
        return o;
    }
    if (auto s = scalar_of(h, self.A->ctx())) return NCElement{self.A, self.A->scalar(*s)};
    return std::nullopt;
}

nb::list word_atoms(const NCAlgebra& A, const Word& w) {
    nb::list out;
    for (uint32_t g : w) out.append(A.atom(g));
    return out;
}

nb::dict report_to_python(const NCAlgebra& A, const ConfluenceReport& r) {
    nb::dict d;
    d["confluent"] = r.confluent;
    d["checked"] = r.checked;
    d["complete"] = r.complete;
    nb::list fails;
    for (const auto& f : r.failures) {
        nb::dict x;
        x["word"] = word_atoms(A, f.word);
        x["first"] = A.to_expr(f.first);
        x["second"] = A.to_expr(f.second);
        fails.append(x);
    }
    d["failures"] = fails;
    nb::list added;
    for (const auto& [w, rhs] : r.added) added.append(nb::make_tuple(word_atoms(A, w), A.to_expr(rhs)));
    d["added"] = added;
    return d;
}

}  // namespace

// A native eta element (audit A6): owns the canonical representation and its algebra,
// so chains of products, shifts, derivatives and sums never round-trip through Expr.
struct EtaElem {
    nb::object owner;            // keeps the Python EtaAlgebra alive
    const EtaAlgebra* A = nullptr;
    EtaAlgebra::Element f;
};

#include "matrices.hpp"
#include "coefficient_tensors.hpp"
#include "polynomial_matrix.hpp"
#include "physics/special.hpp"

void bind_algebra(nb::module_& m) {
    m.def("harmonic_finite", [](const Expr& n, const Expr& r) -> nb::object {
        Expr v = physics::harmonic_finite(n.ctx(), n, r);
        return v ? nb::cast(v) : nb::none();
    });
    m.def("interning_stats", [](Context* ctx) {
        auto s=ctx->interning_stats();nb::dict out;out["nodes"]=s.nodes;out["buckets"]=s.buckets;
        out["used_buckets"]=s.used;out["max_chain"]=s.max_chain;
        out["integer_nodes"]=s.integer_nodes;out["integer_slots"]=s.integer_slots;
        out["integer_max_probe"]=s.integer_max_probe;return out;
    });
    rational_matrices::bind_packed(m);
    m.def("polynomial_matrix_solve", &polynomial_matrices::solve);
    // W9-6: exact det / inverse over Q(symbols) by fraction-free elimination (cpp/linear/symbolic_matrix.hpp); None
    // when an entry is outside Q(symbols).
    m.def("symbolic_matrix", [](const std::string& op, const std::vector<Expr>& entries, size_t n) -> nb::object {
        InterruptScope interrupt;
        if (op == "det") {
            bool polynomial = true;
            auto d = symbolic_det(entries, n, &polynomial);
            return d ? nb::cast(nb::make_tuple(*d, polynomial)) : nb::none();
        }
        auto r = symbolic_inverse(entries, n);
        if (!r) return nb::none();
        return nb::cast(nb::make_tuple(r->values, r->determinant, r->polynomial));
    });
    m.def("coefficient_tensors", &coefficient_tensors);
    m.def("rational_matrix", &rational_matrices::dispatch, nb::arg("op"), nb::arg("left"), nb::arg("right").none(), nb::arg("exponent"), nb::arg("compact_threshold") = 0);
    m.def("rational_matrix_sparse", &rational_matrices::sparse_dispatch, nb::arg("op"), nb::arg("rows"), nb::arg("cols"),
          nb::arg("row_index"), nb::arg("col_index"), nb::arg("values"), nb::arg("rhs").none(), nb::arg("max_slots"),
          nb::arg("max_nnz"), nb::arg("max_bytes"),
          "Exact rank/rref/null/solve of a sparse rational matrix given as 0-based triplets; None when an entry is "
          "not an exact real rational. Results are (rows, cols, values) triplets.");
    // ---------------------------------------------------------------- quotient rings
    // ---------------------------------------------------------------- native polynomials (A6)
    nb::class_<PolyRing>(m, "PolyRing");
    m.def("poly_ring", [](std::vector<Expr> gens, const std::string& order) {
        return std::make_shared<const PolyRing>(std::move(gens), order);
    });
    nb::class_<Poly>(m, "Poly")
        .def_static("from_expr", [](std::shared_ptr<const PolyRing> R, const Expr& e) {
            nb::gil_scoped_release release;
            return Poly::from_expr(std::move(R), e);
        })
        .def_static("generator", &Poly::generator)
        .def_static("constant", [](std::shared_ptr<const PolyRing> R, const Expr& c) {
            if (!is_number(c)) throw UnsupportedDomainError("polynomial ring: a number expected");
            return Poly::constant(std::move(R), num_of(c));
        })
        .def("add", &Poly::add, Release())
        .def("sub", &Poly::sub, Release())
        .def("mul", &Poly::mul, Release())
        .def("neg", &Poly::neg)
        .def("pow", &Poly::pow, Release())
        .def("equal", &Poly::equal)
        .def("hash", &Poly::hash)
        .def("degree", &Poly::degree)
        .def("total_degree", &Poly::total_degree)
        .def("length", &Poly::length)
        .def("is_zero", &Poly::is_zero)
        .def("to_expr", &Poly::to_expr, Release());
    m.def("set_groebner_engine", &set_groebner_engine);
    m.def(
        "groebner_basis",
        [](std::vector<Expr> polys, std::vector<Expr> gens, const std::string& order, unsigned long modulus, bool probabilistic) {
            MonomialOrder o = monomial_order_from_name(order);
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            return groebner_basis(polys, gens, o, modulus, nullptr, nullptr, probabilistic);
        },
        nb::arg("polys"), nb::arg("gens"), nb::arg("order") = "degrevlex", nb::arg("modulus") = 0, nb::arg("probabilistic") = true);
    m.def("rur", [](std::vector<Expr> polys, std::vector<Expr> gens) {
        RURResult r;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            r = rational_univariate_representation(polys, gens);
        }
        nb::dict d;
        d["weights"] = r.weights;
        d["m"] = r.m;
        d["mu"] = r.mu;
        d["g"] = r.g;
        d["dimension"] = r.dimension;
        return d;
    });
    m.def("ideal_dimension", [](std::vector<Expr> polys, std::vector<Expr> gens) {
        IdealDimension d;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            d = ideal_dimension(polys, gens);
        }
        return nb::make_tuple(d.dimension, d.independent);
    });
    m.def("rur_split", [](std::vector<Expr> mm, std::vector<Expr> mu, std::vector<std::vector<Expr>> g) {
        std::vector<RURFactor> r;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            r = rur_split(mm, mu, g);
        }
        nb::list out;
        for (auto& f : r) out.append(nb::make_tuple(f.f, f.multiplicity, f.h));
        return out;
    });
    m.def("evaluate_at_roots", [](std::vector<Expr> f, std::vector<std::vector<Expr>> nums, std::vector<Expr> den, long digits,
                                  bool real_only) {
        std::vector<std::vector<BallResult>> r;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            r = real_only ? evaluate_at_real_roots(f, nums, den, digits) : evaluate_at_roots(f, nums, den, digits);
        }
        nb::list out;
        for (auto& row : r) {
            nb::list l;
            for (auto& b : row) l.append(nb::make_tuple(b.real, b.imag, b.real_d, b.imag_d, b.radius, b.certified));
            out.append(l);
        }
        return out;
    }, nb::arg("f"), nb::arg("nums"), nb::arg("den"), nb::arg("digits"), nb::arg("real_only") = false);
    m.def("groebner_q_stats", [](std::vector<Expr> polys, std::vector<Expr> gens, const std::string& order) {
        gb::QStats st;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            groebner_basis(polys, gens, monomial_order_from_name(order), 0, nullptr, &st);
        }
        nb::dict d;
        d["primes"] = st.primes;
        d["full_runs"] = st.full_runs;
        d["relearned"] = st.relearned;
        d["reconstructions"] = st.reconstructions;
        d["t_learn"] = st.t_learn;
        d["t_replay"] = st.t_replay;
        d["t_lift"] = st.t_lift;
        d["t_reconstruct"] = st.t_reconstruct;
        d["t_verify"] = st.t_verify;
        d["t_layout"] = st.t_layout;
        d["t_check"] = st.t_check;
        d["t_output"] = st.t_output;
        return d;
    });
    m.def("f4_stats", [](std::vector<Expr> polys, std::vector<Expr> gens, const std::string& order, unsigned long modulus,
                         bool monte_carlo) {
        gb::F4Stats st;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            groebner_basis(polys, gens, monomial_order_from_name(order), modulus, &st, nullptr, monte_carlo);
        }
        nb::dict d;
        d["steps"] = st.steps;
        d["pairs"] = st.pairs;
        d["rows"] = st.rows;
        d["columns"] = st.columns;
        d["zero_rows"] = st.zero_rows;
        d["t_symbolic"] = st.t_symbolic;
        d["t_columns"] = st.t_columns;
        d["t_reduce"] = st.t_reduce;
        d["t_echelon"] = st.t_echelon;
        d["t_update"] = st.t_update;
        d["t_final"] = st.t_final;
        return d;
    }, nb::arg("polys"), nb::arg("gens"), nb::arg("order"), nb::arg("modulus"), nb::arg("monte_carlo") = false);
    m.def("groebner_engine", &groebner_engine);
    nb::class_<QuotientRing>(m, "QuotientRing")
        .def("__init__",
             [](QuotientRing* self, std::vector<Expr> gens, std::vector<Expr> rels, const std::string& order) {
                 MonomialOrder o = monomial_order_from_name(order);
                 nb::gil_scoped_release release;
            InterruptScope interruptible;
                 new (self) QuotientRing(std::move(gens), std::move(rels), o);
             },
             nb::arg("generators"), nb::arg("relations"), nb::arg("order") = "lex")
        .def_static("from_basis",
                    [](std::vector<Expr> gens, std::vector<Expr> rels, std::vector<Expr> basis, const std::string& order) {
                        MonomialOrder o = monomial_order_from_name(order);
                        nb::gil_scoped_release release;
            InterruptScope interruptible;
                        return new QuotientRing(std::move(gens), std::move(rels), std::move(basis), o);
                    },
                    nb::rv_policy::take_ownership)
        .def_prop_ro("generators", &QuotientRing::generators)
        .def_prop_ro("relations", &QuotientRing::relations)
        .def_prop_ro("basis", &QuotientRing::basis)
        .def_prop_ro("trivial", &QuotientRing::trivial)
        .def_prop_ro("order", [](const QuotientRing& R) {
            switch (R.order()) {
                case MonomialOrder::Lex: return "lex";
                case MonomialOrder::DegLex: return "deglex";
                default: return "degrevlex";
            }
        })
        .def("dimension", &QuotientRing::dimension)
        .def("standard_monomials", &QuotientRing::standard_monomials)
        .def("reduce", &QuotientRing::reduce, Release())
        .def("is_zero", &QuotientRing::is_zero, Release())
        .def("inverse", &QuotientRing::inverse, Release())
        .def("minimal_polynomial", &QuotientRing::minimal_polynomial, Release())
        .def("branch",
             [](const QuotientRing& R, const Expr& gen, const Expr& var, const Expr& point, bool at_inf,
                const Expr& leading, const Expr& order) {
                 Num n = order_num(order);
                 nb::gil_scoped_release release;
            InterruptScope interruptible;
                 return R.branch(gen, var, point, at_inf, leading, n);
             })
        .def("series",
             [](const QuotientRing& R, const Expr& e, const Expr& var, const Expr& point, bool at_inf,
                const Expr& order, const std::vector<std::pair<Expr, Expr>>& branches) {
                 Num n = order_num(order);
                 nb::gil_scoped_release release;
            InterruptScope interruptible;
                 return R.series(e, var, point, at_inf, n, branches);
             });

    // ---------------------------------------------------------------- modulo p (Modulus -> p)
    m.def("expand_mod", &expand_mod, Release());
    m.def("together_mod", &together_mod, Release());
    m.def("factor_mod", &factor_mod, Release());
    m.def("gcd_mod", &gcd_mod, Release());
    m.def("solve_linear_mod",
          [](const std::vector<Expr>& eqs, const std::vector<Expr>& unknowns, uint64_t p) {
              LinearSolution r;
              {
                  nb::gil_scoped_release release;
            InterruptScope interruptible;
                  r = solve_linear_mod(eqs, unknowns, p);
              }
              nb::dict d;
              d["consistent"] = r.consistent;
              d["unknowns"] = r.unknowns;
              d["values"] = r.values;
              d["free"] = r.free;
              d["rank"] = r.rank;
              d["method"] = r.method;
              d["nonzero_pivots"] = r.nonzero_pivots;
              return d;
          });

    // ---------------------------------------------------------------- code generation
    m.def("generate_code",
          [](const std::vector<Expr>& outputs, const std::vector<Expr>& inputs, const std::string& target, bool complex,
             const std::string& name) {
              CodegenOptions o;
              o.target = target;
              o.complex = complex;
              o.name = name;
              nb::gil_scoped_release release;
            InterruptScope interruptible;
              return generate_code(outputs, inputs, o);
          },
          nb::arg("outputs"), nb::arg("inputs"), nb::arg("target") = "c", nb::arg("complex") = false,
          nb::arg("name") = "ws_eval");
    m.def("codegen_operation_count", &codegen_operation_count, Release());

    // ---------------------------------------------------------------- linear systems
    m.def("solve_linear",
          [](const std::vector<Expr>& eqs, const std::vector<Expr>& unknowns, const std::string& method) {
              LinearSolution r;
              {
                  nb::gil_scoped_release release;
            InterruptScope interruptible;
                  r = solve_linear(eqs, unknowns, method);
              }
              nb::dict d;
              d["consistent"] = r.consistent;
              d["unknowns"] = r.unknowns;
              d["values"] = r.values;
              d["free"] = r.free;
              d["rank"] = r.rank;
              d["method"] = r.method;
              d["nonzero_pivots"] = r.nonzero_pivots;
              return d;
          },
          nb::arg("equations"), nb::arg("unknowns"), nb::arg("method") = "auto");

    m.def("linear_pivot_conditions", [](const std::vector<Expr>& eqs, const std::vector<Expr>& unknowns) {
        return solve_linear(eqs, unknowns, "elimination").nonzero_pivots;
    }, Release());

    // ---------------------------------------------------------------- weighted series
    m.def("series_weighted",
          [](const Expr& e, const std::vector<std::tuple<Expr, Expr, bool, Expr>>& vars, const Expr& order) {
              std::vector<WeightedVar> v;
              for (const auto& [x, p, inf, w] : vars) v.push_back(WeightedVar{x, p, inf, order_num(w)});
              Num n = order_num(order);
              GradedSeries g;
              {
                  nb::gil_scoped_release release;
            InterruptScope interruptible;
                  g = series_weighted(e, v, n);
              }
              nb::list parts;
              for (const auto& [w, x] : g.parts) parts.append(nb::make_tuple(python_fraction(w), x));
              return nb::make_tuple(parts, python_fraction(g.order), g.truncate());
          });

    // ---------------------------------------------------------------- noncommutative algebras
    nb::class_<NCAlgebra>(m, "NCAlgebra")
        .def_prop_ro("families", [](const NCAlgebra& A) {
            nb::list out;
            for (const auto& f : A.families()) out.append(nb::make_tuple(f.name, f.nlabels));
            return out;
        })
        .def_prop_ro("characteristic", &NCAlgebra::characteristic)
        .def_prop_ro("has_ore", &NCAlgebra::has_ore)
        .def("add_relation_text", &NCAlgebra::add_relation_text, nb::arg("text"), nb::arg("dialect") = "surface",
             Release())
        .def("set_ore",
             [](NCAlgebra& A, const std::string& name, const Expr& var, std::optional<Expr> shift, bool derivation) {
                 int f = A.family_index(name);
                 if (f < 0) throw UnsupportedDomainError("algebra: unknown generator '" + name + "'");
                 A.set_ore(f, var, shift ? *shift : Expr(), derivation);
             },
             nb::arg("name"), nb::arg("var"), nb::arg("shift").none(), nb::arg("derivation"))
        .def("set_coefficient_ring",
             [](NCAlgebra& A, const QuotientRing& R) { A.set_coefficient_ring(std::make_shared<QuotientRing>(R)); })
        .def("check_confluence",
             [](NCAlgebra& A, int max_degree, long label_range, bool complete, int max_new_rules) {
                 ConfluenceReport r;
                 {
                     nb::gil_scoped_release release;
            InterruptScope interruptible;
                     r = A.check_confluence(max_degree, label_range, complete, max_new_rules);
                 }
                 return report_to_python(A, r);
             })
        .def("exchange_templates", [](const NCAlgebra& A) {
            nb::list out;
            for (const auto& v : A.exchange_templates()) {
                nb::list rest;
                for (const auto& [c, word] : v.rest) {
                    nb::list w;
                    for (const auto& [f, labels] : word) w.append(nb::make_tuple(f, labels));
                    rest.append(nb::make_tuple(c, w));
                }
                out.append(nb::make_tuple(v.fx, v.vx, v.fy, v.vy, v.lambda, rest));
            }
            return out;
        })
        .def_prop_ro("word_rule_count", &NCAlgebra::word_rule_count)
        .def("rules", [](const NCAlgebra& A) {
            nb::list out;
            for (const auto& [w, rhs] : A.rules()) out.append(nb::make_tuple(word_atoms(A, w), A.to_expr(rhs)));
            return out;
        });

    m.def("nc_algebra", [](std::vector<std::pair<std::string, int>> families, long characteristic, nb::handle ctx_obj) {
        std::vector<NCAlgebra::Family> fs;
        for (auto& [n, k] : families) fs.push_back(NCAlgebra::Family{n, k});
        Context* ctx = ctx_obj.is_none() ? Context::default_context() : nb::cast<Context*>(ctx_obj);
        return std::make_shared<NCAlgebra>(ctx, std::move(fs), characteristic);
    }, nb::arg("families"), nb::arg("characteristic") = 0, nb::arg("context").none() = nb::none());
    m.def("nc_gen", [](std::shared_ptr<NCAlgebra> A, const std::string& name, const std::vector<long>& labels) {
        int f = A->family_index(name);
        if (f < 0) throw UnsupportedDomainError("algebra: unknown generator '" + name + "'");
        return NCElement{A, A->generator(A->gen(f, labels))};
    });
    m.def("nc_parse", [](std::shared_ptr<NCAlgebra> A, const std::string& text, const std::string& dialect) {
        Terms t;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            t = A->parse(text, dialect);
        }
        return NCElement{A, std::move(t)};
    });
    m.def("nc_from_expr", [](std::shared_ptr<NCAlgebra> A, const Expr& e) {
        Terms t;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            t = A->from_expr(e);
        }
        return NCElement{A, std::move(t)};
    });

    auto bin = [](auto f) {
        return [f](const NCElement& a, nb::handle b) -> nb::object {
            auto o = operand(a, b);
            if (!o) return nb::borrow(Py_NotImplemented);
            Terms r;
            {
                nb::gil_scoped_release release;
            InterruptScope interruptible;
                r = f(*a.A, a.t, o->t);
            }
            return nb::cast(NCElement{a.A, std::move(r)});
        };
    };
    nb::class_<NCElement>(m, "NCElement")
        .def_prop_ro("algebra", [](const NCElement& e) { return e.A; })
        .def("__add__", bin([](const NCAlgebra& A, const Terms& x, const Terms& y) { return A.add(x, y); }))
        .def("__radd__", bin([](const NCAlgebra& A, const Terms& x, const Terms& y) { return A.add(y, x); }))
        .def("__sub__", bin([](const NCAlgebra& A, const Terms& x, const Terms& y) { return A.add(x, A.neg(y)); }))
        .def("__rsub__", bin([](const NCAlgebra& A, const Terms& x, const Terms& y) { return A.add(y, A.neg(x)); }))
        .def("__mul__", bin([](const NCAlgebra& A, const Terms& x, const Terms& y) { return A.mul(x, y); }))
        .def("__rmul__", bin([](const NCAlgebra& A, const Terms& x, const Terms& y) { return A.mul(y, x); }))
        .def("__truediv__", [](const NCElement& a, nb::handle b) -> nb::object {
            auto s = scalar_of(b, a.A->ctx());
            if (!s) return nb::borrow(Py_NotImplemented);
            return nb::cast(NCElement{a.A, a.A->scale(a.A->cinv(a.A->coef(*s)), a.t)});
        })
        .def("__neg__", [](const NCElement& a) { return NCElement{a.A, a.A->neg(a.t)}; })
        .def("__pos__", [](const NCElement& a) { return a; })
        .def("__pow__", [](const NCElement& a, long k) {
            Terms r;
            {
                nb::gil_scoped_release release;
            InterruptScope interruptible;
                r = a.A->pow(a.t, k);
            }
            return NCElement{a.A, std::move(r)};
        })
        .def("__xor__", [](const NCElement&, nb::handle) -> NCElement {
            throw nb::type_error("use ** for powers (^ is not exponentiation in Python)");
        })
        .def("__eq__", [](const NCElement& a, nb::handle b) -> nb::object {
            auto o = operand(a, b);
            if (!o) return nb::borrow(Py_NotImplemented);
            Terms d = a.A->add(a.t, a.A->neg(o->t));
            return nb::bool_(d.empty());
        })
        .def("__ne__", [](const NCElement& a, nb::handle b) -> nb::object {
            auto o = operand(a, b);
            if (!o) return nb::borrow(Py_NotImplemented);
            return nb::bool_(!a.A->add(a.t, a.A->neg(o->t)).empty());
        })
        .def("__hash__", [](const NCElement& a) { return (Py_ssize_t)a.A->to_expr(a.t).hash(); })
        .def("__bool__", [](const NCElement& a) { return !a.t.empty(); })
        .def("is_zero", [](const NCElement& a) { return a.t.empty(); })
        .def("__repr__", [](const NCElement& a) {
            return a.A->to_text(a.t, wolfsymb_display_mode() ? "mathematica" : "surface");
        })
        .def("to_text", [](const NCElement& a, const std::string& dialect) { return a.A->to_text(a.t, dialect); },
             nb::arg("dialect") = "surface")
        .def("to_expr", [](const NCElement& a) { return a.A->to_expr(a.t); })
        .def("terms", [](const NCElement& a) {
            nb::list out;
            for (const auto& [w, c] : a.t) out.append(nb::make_tuple(word_atoms(*a.A, w), a.A->coef_expr(c)));
            return out;
        })
        .def("__len__", [](const NCElement& a) { return a.t.size(); })
        .def("commutator", bin([](const NCAlgebra& A, const Terms& x, const Terms& y) { return A.commutator(x, y); }));

    // ---------------------------------------------------------------- η-functions (ETA-1)
    nb::class_<EtaAlgebra>(m, "EtaAlgebra")
        .def(nb::init<Expr>(), nb::arg("variable"))
        .def_prop_ro("variable", &EtaAlgebra::var)
        .def("canonical", [](const EtaAlgebra& E, const Expr& e) { return E.to_expr(E.from_expr(e)); }, Release())
        .def("shift", [](const EtaAlgebra& E, const Expr& e, const Expr& d) { return E.to_expr(E.shift(E.from_expr(e), d)); },
             Release())
        .def("product", [](const EtaAlgebra& E, const Expr& a, const Expr& b) {
                 return E.to_expr(E.mul(E.from_expr(a), E.from_expr(b)));
             }, Release())
        .def("diff", [](const EtaAlgebra& E, const Expr& e) { return E.to_expr(E.diff(E.from_expr(e))); }, Release())
        .def("sigma", [](const EtaAlgebra& E, const Expr& e) { return E.to_expr(E.sigma(E.from_expr(e))); }, Release())
        .def("analytic_split",
             [](const EtaAlgebra& E, const Expr& e, const Expr& line_im) {
                 Num lim = order_num(line_im);
                 std::pair<EtaAlgebra::Element, EtaAlgebra::Element> sp;
                 {
                     nb::gil_scoped_release release;
                     InterruptScope interruptible;
                     sp = E.analytic_split(E.from_expr(e), lim);
                 }
                 return nb::make_tuple(E.to_expr(sp.first), E.to_expr(sp.second));
             })
        .def("half_shift_R",
             [](const EtaAlgebra& E, const Expr& e, const Expr& line_im) {
                 Num lim = order_num(line_im);
                 nb::gil_scoped_release release;
                 InterruptScope interruptible;
                 return E.to_expr(E.half_shift_R(E.from_expr(e), lim));
             })
        .def("terms", [](const EtaAlgebra& E, const Expr& e) {
            EtaAlgebra::Element f;
            {
                nb::gil_scoped_release release;
            InterruptScope interruptible;
                f = E.from_expr(e);
            }
            nb::list out;
            for (auto& [mono, c] : f) {
                nb::list fs;
                for (auto& [base, w] : mono) fs.append(nb::make_tuple(base, w));
                out.append(nb::make_tuple(c.to_expr(E.var()), fs));
            }
            return out;
        });
    // Operand conversion: another element of the same algebra, or an expression / number.
    auto eta_operand = [](const EtaElem& self, nb::handle o) -> EtaAlgebra::Element {
        if (nb::isinstance<EtaElem>(o)) {
            const EtaElem& b = nb::cast<const EtaElem&>(o);
            if (b.A != self.A) throw UnsupportedDomainError("eta: elements of different algebras");
            return b.f;
        }
        std::optional<Expr> se = scalar_of(o, self.A->ctx());
        if (!se) throw nb::type_error("eta: cannot combine an EtaElement with this object");
        Expr e = *se;
        nb::gil_scoped_release release;
        InterruptScope interruptible;
        return self.A->from_expr(e);
    };
    auto wrap = [](const EtaElem& like, EtaAlgebra::Element f) { return EtaElem{like.owner, like.A, std::move(f)}; };
    nb::class_<EtaElem>(m, "EtaElement")
        .def("to_expr", [](const EtaElem& a) { return a.A->to_expr(a.f); })
        .def("__repr__", [](const EtaElem& a) { return print_text(a.A->to_expr(a.f), wolfsymb_display_mode() ? "mathematica" : "surface"); })
        .def("__len__", [](const EtaElem& a) { return a.f.size(); })
        .def("__bool__", [](const EtaElem& a) { return !a.f.empty(); })
        .def("__add__", [=](const EtaElem& a, nb::handle b) {
            auto g = eta_operand(a, b);
            nb::gil_scoped_release r;
            return wrap(a, a.A->add(a.f, g));
        })
        .def("__radd__", [=](const EtaElem& a, nb::handle b) {
            auto g = eta_operand(a, b);
            nb::gil_scoped_release r;
            return wrap(a, a.A->add(g, a.f));
        })
        .def("__sub__", [=](const EtaElem& a, nb::handle b) {
            auto g = eta_operand(a, b);
            nb::gil_scoped_release r;
            return wrap(a, a.A->add(a.f, a.A->scale(PF::constant(a.A->ctx()->minus_one()), g)));
        })
        .def("__rsub__", [=](const EtaElem& a, nb::handle b) {
            auto g = eta_operand(a, b);
            nb::gil_scoped_release r;
            return wrap(a, a.A->add(g, a.A->scale(PF::constant(a.A->ctx()->minus_one()), a.f)));
        })
        .def("__neg__", [=](const EtaElem& a) { return wrap(a, a.A->scale(PF::constant(a.A->ctx()->minus_one()), a.f)); })
        .def("__mul__", [=](const EtaElem& a, nb::handle b) {
            auto g = eta_operand(a, b);
            nb::gil_scoped_release r;
            InterruptScope interruptible;
            return wrap(a, a.A->mul(a.f, g));
        })
        .def("__rmul__", [=](const EtaElem& a, nb::handle b) {
            auto g = eta_operand(a, b);
            nb::gil_scoped_release r;
            InterruptScope interruptible;
            return wrap(a, a.A->mul(g, a.f));
        })
        .def("__pow__", [=](const EtaElem& a, long k) {
            if (k < 0) throw UnsupportedDomainError("eta: only nonnegative powers");
            nb::gil_scoped_release r;
            InterruptScope interruptible;
            EtaAlgebra::Element acc = a.A->scalar(PF::constant(a.A->ctx()->one())), base = a.f;
            while (k > 0) {
                if (k & 1) acc = a.A->mul(acc, base);
                k >>= 1;
                if (k) base = a.A->mul(base, base);
            }
            return wrap(a, std::move(acc));
        })
        .def("__eq__", [=](const EtaElem& a, nb::handle b) {
            auto g = eta_operand(a, b);
            return a.A->add(a.f, a.A->scale(PF::constant(a.A->ctx()->minus_one()), g)).empty();
        })
        .def("shift", [=](const EtaElem& a, const Expr& d) {
            nb::gil_scoped_release r;
            InterruptScope interruptible;
            return wrap(a, a.A->shift(a.f, d));
        })
        .def("diff", [=](const EtaElem& a) {
            nb::gil_scoped_release r;
            InterruptScope interruptible;
            return wrap(a, a.A->diff(a.f));
        })
        .def("sigma", [=](const EtaElem& a) {
            nb::gil_scoped_release r;
            InterruptScope interruptible;
            return wrap(a, a.A->sigma(a.f));
        })
        .def("analytic_split", [=](const EtaElem& a, const Expr& line_im) {
            Num lim = order_num(line_im);
            std::pair<EtaAlgebra::Element, EtaAlgebra::Element> sp;
            {
                nb::gil_scoped_release r;
                InterruptScope interruptible;
                sp = a.A->analytic_split(a.f, lim);
            }
            return nb::make_tuple(wrap(a, std::move(sp.first)), wrap(a, std::move(sp.second)));
        })
        .def("half_shift_R", [=](const EtaElem& a, const Expr& line_im) {
            Num lim = order_num(line_im);
            nb::gil_scoped_release r;
            InterruptScope interruptible;
            return wrap(a, a.A->half_shift_R(a.f, lim));
        });
    m.def("eta_element", [](nb::object algebra, const Expr& e) {
        const EtaAlgebra& E = nb::cast<const EtaAlgebra&>(algebra);
        EtaAlgebra::Element f;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            f = E.from_expr(e);
        }
        return EtaElem{algebra, &E, std::move(f)};
    });
    m.def("eta_stuffle", [](const std::vector<int>& a, const std::vector<int>& b) { return stuffle(a, b); });
    m.def("eta_asymptotic", [](const std::vector<int>& w, long count, Context* ctx) {
        std::vector<Num> c;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            c = eta_asymptotic(w, count);
        }
        std::vector<Expr> out;
        for (auto& v : c) out.push_back(number(ctx, v));
        return out;
    });
    m.def("eta_value_at_lattice", [](const std::vector<int>& w, long n, Context* ctx) {
        return eta_value_at_lattice(ctx, w, n);
    });
    m.def("eta_taylor_coeff", [](const std::vector<int>& w, const Expr& a0, long n) {
        nb::gil_scoped_release release;
        InterruptScope interruptible;
        return eta_taylor_coeff(a0.ctx(), w, a0, n);
    });
    m.def("eta_eval_batch", [](const std::vector<std::vector<int>>& words, const std::vector<Expr>& pts, long digits) {
        if (digits < 1 || digits > 100000) throw UnsupportedDomainError("eta_eval_batch: digits must be between 1 and 100000");
        size_t nw = words.size(), np = pts.size(), total = nw * np;
        slong prec = (slong)std::ceil(digits * 3.3219280948873623) + 16;
        slong wp = prec + 32;
        std::vector<std::vector<std::tuple<std::string, std::string, double>>> result(
            nw, std::vector<std::tuple<std::string, std::string, double>>(np));
        if (total == 0) return result;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            acb_ptr u_vec = _acb_vec_init((slong)np);
            acb_ptr out = _acb_vec_init((slong)total);
            try {
                for (size_t j = 0; j < np; ++j) evaluate_acb_at(pts[j], u_vec + j, wp);
                eta_acb_batch(out, words, u_vec, np, prec);
                for (size_t i = 0; i < nw; ++i)
                    for (size_t j = 0; j < np; ++j) {
                        BallResult b = ball_result(out + (i * np + j), digits);
                        result[i][j] = {std::move(b.real), std::move(b.imag), b.radius};
                    }
            } catch (...) {
                _acb_vec_clear(u_vec, (slong)np);
                _acb_vec_clear(out, (slong)total);
                throw;
            }
            _acb_vec_clear(u_vec, (slong)np);
            _acb_vec_clear(out, (slong)total);
        }
        return result;
    });

    // ---------------------------------------------------------------- MZV reduction
    m.def("zeta_reduce", &zeta_reduce, nb::arg("e"), nb::arg("even_basis") = "pi", Release());
    m.def("zeta_generators", [](int w, int level) { return zeta_generators(w, level); }, nb::arg("weight"),
          nb::arg("level") = 1, Release());
    m.def("zeta_dimension", &zeta_dimension);

    // ---------------------------------------------------------------- integer relations
    m.def("lattice_reduce", &lattice_reduce, nb::arg("rows"), nb::arg("textbook") = false, Release());
    m.def("howell_form", &howell_form, nb::arg("rows"), nb::arg("modulus"), Release());
    m.def("congruence_kernel", &congruence_kernel, nb::arg("rows"), nb::arg("modulus"), Release());
    m.def("saturate", &saturate, nb::arg("rows"), Release());
    m.def("integer_kernel", &integer_kernel, nb::arg("rows"), Release());
    m.def("hnf_modular", &hnf_modular, nb::arg("rows"), nb::arg("modulus"), Release());
    m.def("lattice_reduce_params", &lattice_reduce_params, nb::arg("rows"), nb::arg("delta"), nb::arg("eta"),
          nb::arg("removal_bound_sq"), Release());
    m.def("bkz_reduce", &bkz_reduce, nb::arg("rows"), nb::arg("block_size"), nb::arg("delta"), nb::arg("max_tours"),
          nb::arg("max_nodes"), nb::arg("prune") = std::vector<double>{}, Release());
    m.def("enumerate_lattice", [](const Rows& basis, std::optional<std::vector<Expr>> target, const Expr& radius_sq,
                                  long max_count, long max_nodes, const std::vector<double>& prune, long trials,
                                  long preprocess, unsigned long seed) {
              return enumerate_lattice(basis, target ? &*target : nullptr, radius_sq, max_count, max_nodes, prune,
                                       trials, preprocess, seed);
          },
          nb::arg("basis"), nb::arg("target").none(), nb::arg("radius_sq"), nb::arg("max_count"), nb::arg("max_nodes"),
          nb::arg("prune") = std::vector<double>{}, nb::arg("trials") = 1, nb::arg("preprocess") = 0,
          nb::arg("seed") = 0, Release());
    m.def("hermite_decomposition", &hermite_decomposition, nb::arg("rows"), nb::arg("transform") = true, Release(),
          "{U, H} (or {H} without transform): the Hermite normal form H of an integer matrix and unimodular U.A = H.");
    m.def("find_integer_relation", [](const std::vector<Expr>& values, long digits, const Expr& max_coeff) {
        IntegerRelation r;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            r = find_integer_relation(values, digits, max_coeff);
        }
        return nb::make_tuple(r.status, r.coefficients, r.digits, r.check_digits, r.residual_log10);
    });

    m.def("constant_is_zero", [](const Expr& e) -> nb::object {
        std::optional<bool> z;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            z = constant_is_zero(e);
        }
        if (!z) return nb::none();
        return nb::bool_(*z);
    });
    m.def("normalize_constants", &normalize_constants, Release());
}
