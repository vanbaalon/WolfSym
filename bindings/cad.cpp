// Python binding of the CAD lifting engine (cpp/cad/lift.hpp) for python/wolfsymb/cad.py.
#include <flint/fmpq.h>
#include <flint/qqbar.h>

#include <functional>

#include <nanobind/nanobind.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "algebraic/algebraic.hpp"
#include "cad/cover.hpp"
#include "cad/lift.hpp"
#include "cad/project.hpp"

namespace nb = nanobind;
using namespace wolfsymb;
using wolfsymb::cad::Engine;

namespace {

std::string zstr(const fmpz_t z) {
    char* c = fmpz_get_str(nullptr, 10, z);
    std::string s(c);
    flint_free(c);
    return s;
}

nb::object alg(const qqbar_t v) {
    algebraic::AlgNum a;
    qqbar_set(const_cast<qqbar_struct*>(a.raw()), v);
    return nb::cast(std::move(a));
}

}  // namespace

void bind_cad(nb::module_& m) {
    m.def("cad_cover",
          [](int n, const std::vector<cad::Terms>& atom_polys, const std::vector<std::pair<int, int>>& specs,
             const std::vector<std::pair<int, std::vector<int>>>& tree, const std::vector<int>& quant, bool want) {
              // cylindrical algebraic covering: (truth, witness [(0, num, den) | (1, AlgNum)], stats)
              std::vector<cad::TreeInput> ts(tree.size());
              for (size_t i = 0; i < tree.size(); ++i) {
                  ts[i].type = tree[i].first;
                  ts[i].args = tree[i].second;
              }
              std::vector<cad::CoverCoord> wit;
              cad::CoverStats st;
              int r = cad::cover_decide(n, atom_polys, specs, ts, quant, want ? &wit : nullptr, &st);
              nb::list w;
              for (auto& c : wit) {
                  if (c.rational) w.append(nb::make_tuple(0, zstr(fmpq_numref(c.q.v)), zstr(fmpq_denref(c.q.v))));
                  else w.append(nb::make_tuple(1, alg(c.a.v)));
              }
              nb::dict d;
              d["samples"] = st.samples;
              d["intervals"] = st.intervals;
              d["characterizations"] = st.characterizations;
              d["rational_roots"] = st.rational_roots;
              d["numeric_roots"] = st.numeric_roots;
              d["exact_roots"] = st.exact_roots;
              d["upgrades"] = st.upgrades;
              d["field_roots"] = st.field_roots;
              return nb::make_tuple(r, w, d);
          });
    nb::class_<Engine>(m, "CadEngine")
        .def_static(
            "create",
            [](int n, const std::vector<cad::Terms>& atom_polys, const std::vector<int>& ec_candidates, bool use_ec,
               const std::vector<std::pair<int, int>>& atom_specs, const std::vector<std::pair<int, std::vector<int>>>& tree,
               const std::vector<int>& quant) {
                // Lazard projection in C++ and the engine on it; returns (engine, [(level, degree, terms)], ec)
                cad::Projection pr = cad::project(n, atom_polys, ec_candidates, use_ec);
                std::vector<cad::AtomInput> as;
                for (auto [ai, op] : atom_specs) {
                    cad::AtomInput a;
                    a.sign = pr.atoms.at(ai).first;
                    a.factors = pr.atoms.at(ai).second;
                    a.op = op;
                    as.push_back(std::move(a));
                }
                std::vector<cad::TreeInput> ts(tree.size());
                for (size_t i = 0; i < tree.size(); ++i) {
                    ts[i].type = tree[i].first;
                    ts[i].args = tree[i].second;
                }
                auto* e = new Engine(n, pr.polys, pr.res, as, ts, quant);
                nb::list info;
                for (size_t i = 0; i < pr.polys.size(); ++i)
                    info.append(nb::make_tuple(pr.polys[i].level, (int)pr.polys[i].coef.size() - 1, pr.terms[i],
                                               pr.polys[i].lifted));
                return nb::make_tuple(nb::cast(e, nb::rv_policy::take_ownership), info, pr.ec);
            })
        .def("set_callbacks",
             [](Engine& e, nb::object stack_fn, nb::object sign_fn, nb::object lazard_fn) {
                 e.exact_stack = [stack_fn](int node, const std::vector<int>& polys) {
                     nb::object r = stack_fn(node, polys);
                     std::vector<std::optional<std::vector<std::pair<cad::Qb, int>>>> out;
                     for (nb::handle item : r) {
                         if (item.is_none()) {
                             out.emplace_back(std::nullopt);
                             continue;
                         }
                         std::vector<std::pair<cad::Qb, int>> v;
                         for (nb::handle pr : item) {
                             nb::tuple t = nb::borrow<nb::tuple>(pr);
                             const auto& a = nb::cast<const algebraic::AlgNum&>(t[0]);
                             v.emplace_back();
                             qqbar_set(v.back().first.v, a.raw());
                             v.back().second = nb::cast<int>(t[1]);
                         }
                         out.emplace_back(std::move(v));
                     }
                     return out;
                 };
                 e.exact_sign = [sign_fn](int node, int poly) { return nb::cast<int>(sign_fn(node, poly)); };
                 e.lazard = [lazard_fn](int node, int poly) {
                     return nb::cast<std::vector<std::pair<std::vector<int>, std::string>>>(lazard_fn(node, poly));
                 };
             })
        .def("num_polys", &Engine::num_polys)
        .def("poly_terms", &Engine::poly_terms)
        .def("build", &Engine::build, nb::arg("m"), nb::arg("early") = true)
        .def("decide_root", &Engine::decide_root)
        .def("search", &Engine::search)
        .def("coef_sign", &Engine::coef_sign)
        .def("poly_sign", &Engine::poly_sign)
        .def("size", &Engine::size)
        .def("nodes",
             [](const Engine& e, int start) {
                 nb::list out;
                 for (int i = start; i < e.size(); ++i) {
                     const auto& nd = e.node(i);
                     out.append(nb::make_tuple(nd.parent, nd.level, nd.section, nd.refs, nd.truth, nd.child0, nd.nchild));
                 }
                 return out;
             })
        .def("tree",
             [](const Engine& e, int m, bool prune) {
                 // the nodes of the first m levels below the root, without the inside of subtrees that hold no true
                 // leaf: (id, parent, level, section, refs, truth, child0, nchild, any_true)
                 std::vector<char> any(e.size(), 0);
                 std::function<bool(int)> rec = [&](int i) -> bool {
                     const auto& nd = e.node(i);
                     bool t;
                     if (nd.level == m || nd.nchild < 0) {
                         t = nd.truth == 1;
                     } else {
                         t = false;
                         for (int c = 0; c < nd.nchild; ++c) t = rec(nd.child0 + c) || t;
                     }
                     any[i] = t;
                     return t;
                 };
                 rec(0);
                 nb::list out;
                 std::function<void(int)> emit = [&](int i) {
                     const auto& nd = e.node(i);
                     out.append(nb::make_tuple(i, nd.parent, nd.level, nd.section, nd.refs, nd.truth, nd.child0,
                                               nd.nchild, (bool)any[i] || !prune));
                     if ((any[i] || !prune) && nd.level < m && nd.nchild > 0)
                         for (int c = 0; c < nd.nchild; ++c) emit(nd.child0 + c);
                 };
                 emit(0);
                 return out;
             })
        .def("node_info",
             [](const Engine& e, int i) {
                 const auto& nd = e.node(i);
                 return nb::make_tuple(nd.parent, nd.level, nd.section, nd.refs, nd.truth, nd.child0, nd.nchild);
             })
        .def("make_exact", &Engine::make_exact)
        .def("coord",
             [](const Engine& e, int i) -> nb::object {
                 const auto& nd = e.node(i);
                 if (nd.ck == Engine::RAT)
                     return nb::make_tuple(0, zstr(fmpq_numref(nd.q.v)), zstr(fmpq_denref(nd.q.v)));
                 if (nd.ck == Engine::EXACT) return nb::make_tuple(1, alg(nd.a.v));
                 return nb::make_tuple(2);
             })
        .def("more_points",
             [](Engine& e, int leaf, int count) {
                 std::vector<std::pair<std::string, std::string>> out;
                 for (auto& q : e.more_points(leaf, count))
                     out.push_back({zstr(fmpq_numref(q.v)), zstr(fmpq_denref(q.v))});
                 return out;
             })
        .def("stats", [](const Engine& e) {
            nb::dict d;
            d["numeric"] = e.stat_numeric;
            d["nf"] = e.stat_nf;
            d["exact"] = e.stat_exact;
            d["rational"] = e.stat_rational;
            d["refine"] = e.stat_refine;
            d["callback_sign"] = e.stat_callback_sign;
            d["lazard"] = e.stat_lazard;
            d["nodes"] = e.size();
            return d;
        });
}
