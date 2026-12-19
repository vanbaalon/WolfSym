// Python bindings for the hep-th tools: IBP reduction (cpp/ibp), and later symbols, intersection numbers and
// Feynman-integral differential equations.
#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include <optional>

#include <nanobind/stl/optional.h>

#include "core/deadline.hpp"
#include "ibp/ibp.hpp"
#include "symbols/symbol.hpp"
#include "intersection/intersection.hpp"
#include "de/de.hpp"
#include "polylog/hplalg.hpp"
#include "polylog/svgpl.hpp"
#include "polylog/ssum.hpp"
#include "polylog/svhpl.hpp"
#include "polylog/mpltools.hpp"
#include "feynman/graph.hpp"
#include "feynman/graphical.hpp"
#include "hyperlog/dimreg.hpp"
#include "hyperlog/hyperlog.hpp"

namespace nb = nanobind;
using namespace wolfsymb;

void bind_hep(nb::module_& m) {
    m.def("ibp_reduce", [](const std::vector<Expr>& loop, const std::vector<Expr>& external, const std::vector<Expr>& props,
                           const std::vector<std::tuple<int, int, Expr>>& kin, const std::vector<std::vector<int>>& targets,
                           const Expr& d, int max_dots, int max_numerator, int threads, int symmetries,
                           int syzygy_degree, bool laporta) {
        ibp::FamilySpec f{loop, external, props, kin};
        ibp::Options o;
        o.symmetries = symmetries;
        o.syzygy_degree = syzygy_degree;
        o.laporta = laporta;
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
        stats["syzygy_relations"] = r.syzygy_relations;
        return nb::make_tuple(r.masters, r.coefficients, r.zero_sectors, stats);
    }, nb::arg("loop"), nb::arg("external"), nb::arg("propagators"), nb::arg("kinematics"), nb::arg("targets"),
       nb::arg("d"), nb::arg("max_dots") = -1, nb::arg("max_numerator") = -1, nb::arg("threads") = 0,
       nb::arg("symmetries") = 2, nb::arg("syzygy_degree") = 0, nb::arg("laporta") = true);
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
    m.def("symbol_integrable_dimensions",
          static_cast<std::vector<long> (*)(const std::vector<Expr>&, int, const std::vector<Expr>&)>(&symbols::integrable_dimensions), nb::arg("letters"), nb::arg("max_weight"),
          nb::arg("first_entries") = std::vector<Expr>{}, Release());
    using Pairs = std::vector<std::pair<Expr, Expr>>;
    auto constraints = [](const std::vector<Expr>& first, const std::vector<Expr>& last, const Pairs& initial,
                          const Pairs& adjacent) {
        symbols::SymbolConstraints c;
        c.first_entries = first;
        c.last_entries = last;
        c.initial_forbidden = initial;
        c.adjacent_forbidden = adjacent;
        return c;
    };
    m.def("symbol_constrained_dimensions",
          [constraints](const std::vector<Expr>& letters, int w, const std::vector<Expr>& first,
                        const std::vector<Expr>& last, const Pairs& initial, const Pairs& adjacent) {
              return symbols::integrable_dimensions(letters, w, constraints(first, last, initial, adjacent));
          }, Release());
    m.def("symbol_lift", &symbols::lift_symbol, Release());
    m.def("mpl_coaction", &symbols::coaction, nb::arg("f"), nb::arg("right_weight") = -1, Release());
    m.def("symbol_integrable_basis",
          [constraints](const std::vector<Expr>& letters, int w, const std::vector<Expr>& first,
                        const std::vector<Expr>& last, const Pairs& initial, const Pairs& adjacent, size_t max_terms) {
              return symbols::integrable_basis(letters, w, constraints(first, last, initial, adjacent), max_terms);
          }, Release());

    // ---------------------------------------------------------------- intersection numbers
    m.def("twisted_dlog", &intersection::dlog_twist, Release());
    m.def("intersection_number", &intersection::intersection_number, Release());
    m.def("intersection_number_2", &intersection::intersection_number_2, Release());
    m.def("intersection_decompose_2", &intersection::decompose_2, Release());
    m.def("intersection_matrix", &intersection::intersection_matrix, Release());
    m.def("intersection_decompose", &intersection::decompose, Release());
    m.def("intersection_connection", &intersection::connection_matrix, Release());
    m.def("intersection_critical_points", &intersection::critical_points, Release());

    // ---------------------------------------------------------------- Feynman-integral differential equations
    m.def("de_gauge_transform", &de::gauge_transform, Release());
    m.def("de_singular_points", [](const de::Mat& A, const Expr& x) {
        std::vector<de::SingularPoint> sps;
        {
            nb::gil_scoped_release release;
            InterruptScope interruptible;
            sps = de::singular_points(A, x);
        }
        nb::list out;
        for (auto& sp : sps) out.append(nb::make_tuple(sp.infinity ? nb::object(nb::str("infinity")) : nb::cast(sp.point),
                                                       sp.rank, sp.residue));
        return out;
    });
    m.def("de_is_fuchsian", &de::is_fuchsian, Release());
    m.def("de_is_epsilon_form", &de::is_epsilon_form, Release());
    m.def("de_epsilon_factor", &de::epsilon_factor, Release());
    m.def("de_solve_canonical", &de::solve_canonical, Release());
    m.def("de_balance", &de::balance, Release());
    m.def("de_fuchsify", &de::fuchsify, Release());
    m.def("de_normalize", &de::normalize, Release());
    m.def("de_epsilon_form", &de::epsilon_form, Release());
    m.def("de_block_triangular", &de::block_triangular, Release());
    m.def("de_transport", [](const std::vector<de::Mat>& A, const std::vector<Expr>& vars,
                             const std::vector<std::vector<Expr>>& path, const de::Mat& initial, long digits) {
        de::Transport t;
        {
            nb::gil_scoped_release r;
            t = de::transport(A, vars, path, initial, digits);
        }
        nb::dict d;
        d["rows"] = t.rows;
        d["cols"] = t.cols;
        d["display"] = t.display;
        d["dump"] = t.dump;
        d["min_distance"] = t.min_distance;
        d["prec"] = t.prec;
        return d;
    });

    m.def("hpl_shuffle_expand", &hpl_shuffle_expand, Release());
    m.def("hpl_at_one", &hpl_at_one, Release());
    m.def("hpl_transform", &hpl_transform, Release());
    m.def("hpl_series", &hpl_series, Release());
    m.def("svhpl", &svhpl, Release());

    // single-valued HPLs (cpp/polylog/svhpl.hpp); maps are returned as lists of (word, coefficient)
    using Lin = std::vector<std::pair<std::vector<int>, Expr>>;
    auto lin = [](const SVLin& f) { return Lin(f.begin(), f.end()); };
    m.def("sv_expansion", &sv_expansion, Release());
    m.def("sv_expanded", &sv_expanded, Release());
    // single-valued multiple polylogarithms with arbitrary letters (cpp/polylog/svgpl)
    using OptE = std::optional<Expr>;
    auto oe = [](const OptE& e) { return e ? *e : Expr(); };
    m.def("svg_expand", [oe](const Expr& e, const OptE& zb) { return svg_expand(e, oe(zb)); }, nb::arg("e"), nb::arg("zb").none(), Release());
    m.def("svg_dz", [oe](const Expr& e, const Expr& z, const OptE& zb) { return svg_dz(e, z, oe(zb)); }, nb::arg("e"), nb::arg("z"), nb::arg("zb").none(), Release());
    m.def("svg_dzbar", [oe](const Expr& e, const Expr& z, const OptE& zb) { return svg_dzbar(e, z, oe(zb)); }, nb::arg("e"), nb::arg("z"), nb::arg("zb").none(), Release());
    m.def("svg_conjugate", [oe](const Expr& e, const Expr& z, const OptE& zb) { return svg_conjugate(e, z, oe(zb)); }, nb::arg("e"), nb::arg("z"), nb::arg("zb").none(), Release());
    m.def("svg_shift", &svg_shift, Release());
    m.def("svg_series", [oe](const Expr& e, const Expr& z, const Expr& c, bool inf, const Expr& L, int order, const OptE& zb) {
        return svg_series(e, z, c, inf, L, order, oe(zb)); }, nb::arg("e"), nb::arg("z"), nb::arg("c"), nb::arg("inf"), nb::arg("L"), nb::arg("order"), nb::arg("zb").none(), Release());
    m.def("svg_integrate", [oe](const Expr& e, const Expr& z, const std::string& wrt, const OptE& zb) {
        return svg_integrate(e, z, wrt, oe(zb)); }, nb::arg("e"), nb::arg("z"), nb::arg("wrt"), nb::arg("zb").none(), Release());
    m.def("svg_plane_integral", [oe](const Expr& e, const Expr& z, const OptE& zb, const OptE& ext) { return svg_plane_integral(e, z, oe(zb), oe(ext)); }, nb::arg("e"), nb::arg("z"), nb::arg("zb").none(), nb::arg("ext").none() = nb::none(), Release());
    m.def("svg_plane_integral_cutoff", [oe](const Expr& e, const Expr& z, const OptE& zb, const std::vector<std::tuple<bool, Expr, Expr>>& radii, const OptE& ext) {
        std::vector<SvRadius> rs;
        for (auto& [inf, at, log2] : radii) rs.push_back({inf, at, log2});
        return svg_plane_integral_cutoff(e, z, oe(zb), rs, oe(ext)); }, nb::arg("e"), nb::arg("z"), nb::arg("zb").none(), nb::arg("radii"), nb::arg("ext").none() = nb::none(), Release());
    m.def("svg_plane_integral_points", [oe](const Expr& e, const Expr& z, const OptE& zb, const OptE& ext) {
        std::vector<std::tuple<bool, Expr, std::vector<Expr>>> out;
        for (auto& [p, cs] : svg_plane_integral_points(e, z, oe(zb), oe(ext))) out.emplace_back(p.inf, p.at, cs);
        return out; }, nb::arg("e"), nb::arg("z"), nb::arg("zb").none(), nb::arg("ext").none() = nb::none(), Release());
    m.def("svg_fibration", [oe](const Expr& e, const Expr& z, const OptE& zb) { return svg_fibration(e, z, oe(zb)); }, nb::arg("e"), nb::arg("z"), nb::arg("zb").none(), Release());
    m.def("svg_shuffle", &svg_shuffle, nb::arg("e"), nb::arg("collected") = false, Release());
    m.def("svg_regular_value", [oe](const Expr& e, const Expr& z, const Expr& c, bool inf, const OptE& zb, const OptE& ext) {
        return svg_regular_value(e, z, c, inf, oe(zb), oe(ext)); }, nb::arg("e"), nb::arg("z"), nb::arg("c"), nb::arg("inf"), nb::arg("zb").none(), nb::arg("ext").none(), Release());
    m.def("svg_convolve_log", [oe](const Expr& rho, const Expr& v, const Expr& u, const OptE& vb, const std::vector<std::tuple<bool, Expr, Expr>>& radii, const OptE& ext) {
        std::vector<SvRadius> rs;
        for (auto& [inf, at, log2] : radii) rs.push_back({inf, at, log2});
        return svg_convolve_log(rho, v, u, oe(vb), rs, oe(ext)); }, nb::arg("rho"), nb::arg("v"), nb::arg("u"), nb::arg("vb").none(), nb::arg("radii"), nb::arg("ext").none(), Release());
    m.def("svg_weight", &svg_weight, Release());
    m.def("svg_map", &svg_map, Release());
    // graphical functions (cpp/feynman/graphical)
    m.def("graphical_function", &feynman::graphical_function, Release());
    m.def("graphical_append", &feynman::graphical_append, Release());
    m.def("phi4_period", &feynman::phi4_period, Release());
    m.def("sv_expand", [](const Expr& e) { return sv_expand(e); }, Release());
    m.def("sv_coefficients", [lin](const Expr& e, const Expr& z, const Expr& zb, const std::string& conv) {
        return lin(sv_coefficients(e, z, zb, conv)); }, Release());
    m.def("sv_reduce", &sv_reduce, Release());
    m.def("sv_is_single_valued", &sv_is_single_valued, Release());
    m.def("sv_shuffle", &sv_shuffle, Release());
    m.def("sv_transform_table", [lin](const std::vector<int>& w, const std::string& kind, const std::string& conv) {
        return lin(sv_transform_table(w, kind, conv)); }, Release());
    m.def("sv_transform", &sv_transform, Release());
    m.def("sv_rewrite", &sv_rewrite, Release());
    m.def("sv_at_one", &sv_at_one, Release());
    m.def("sv_expansion_at_zero", &sv_expansion_at_zero, Release());
    m.def("sv_series", &sv_series, Release());
    m.def("sv_diagonal", &sv_diagonal, Release());
    m.def("sv_dz", &sv_dz, Release());
    m.def("sv_dzbar", &sv_dzbar, Release());
    m.def("kn_shift", &kn_shift, Release());
    m.def("kn_crossing", &kn_crossing, Release());
    m.def("kn_symmetrize", &kn_symmetrize, Release());
    m.def("hpl_coefficient", &hpl_coefficient, Release());
    m.def("zsum_generating", &zsum_generating, Release());
    m.def("zsum_stuffle", &zsum_stuffle, Release());
    m.def("zeta_reg", &zeta_reg, Release());
    // nested harmonic sums and their continuations (cpp/polylog/ssum.hpp)
    m.def("ssum_continue", &ssum_continue, Release());
    m.def("ssum_mellin", &ssum_mellin, Release());
    m.def("ssum_stuffle", &ssum_stuffle, Release());
    m.def("zsum_to_ssum", &zsum_to_ssum, Release());
    m.def("sv_ones", &sv_ones, Release());
    m.def("sv_word_orbit", &sv_word_orbit, Release());
    m.def("sv_canonical_word", &sv_canonical_word, Release());

    // PolyLogTools-style word tools (cpp/polylog/mpltools.hpp) and the symbol Lie coalgebra (symbols/cobracket.cpp)
    m.def("lyndon_decompose", &lyndon_decompose, Release());
    m.def("extract_zeros", &extract_zeros, Release());
    m.def("to_classical_polylogs", &to_classical_polylogs, Release());
    m.def("is_lyndon", &is_lyndon, Release());
    m.def("lyndon_factorization", &lyndon_factorization, Release());
    m.def("symbol_product_projector", &symbols::symbol_product_projector, Release());
    m.def("symbol_antipode", &symbols::symbol_antipode, Release());
    m.def("symbol_cobracket", &symbols::symbol_cobracket, Release());
    m.def("symbol_nonclassical_components", &symbols::nonclassical_components, Release());
    m.def("coproduct_component", &symbols::coproduct_component, Release());
    m.def("li_to_g", &li_to_g, Release());
    m.def("g_to_li", &g_to_li, Release());

    // Feynman graphs, HyperInt-style (cpp/feynman/graph.hpp)
    m.def("graph_polynomial", &feynman::graph_polynomial, Release());
    m.def("second_polynomial", &feynman::second_polynomial, Release());
    m.def("forest_polynomial", &feynman::forest_polynomial, Release());
    m.def("polynomial_reduction", [](const std::vector<Expr>& polys, const std::vector<Expr>& vars, bool fubini, int max_size) {
        std::vector<std::tuple<std::vector<Expr>, bool, std::vector<Expr>>> out;
        for (auto& r : feynman::polynomial_reduction(polys, vars, fubini, max_size)) out.emplace_back(r.vars, r.defined, r.polys);
        return out;
    }, Release());
    m.def("linear_reducible_orders", &feynman::linear_reducible_orders, Release());

    // hyperlogarithms in several variables (cpp/hyperlog): fibration basis and integration over (0, oo)^n
    m.def("hlog_fibration_basis", &hyperlog::fibration_basis, Release());
    m.def("hlog_integrate", &hyperlog::integrate, Release());
    m.def("hlog_primitive", &hyperlog::primitive, Release());
    m.def("hlog_g_series", &hyperlog::g_series, Release());
    m.def("hlog_find_divergences", [](const Expr& f, const std::vector<Expr>& vars, const Expr& eps) {
        std::vector<std::pair<std::vector<int>, Expr>> out;
        for (auto& d : hyperlog::find_divergences(f, vars, eps)) out.push_back({d.scaling, d.degree});
        return out;
    }, Release());
    m.def("hlog_dimreg", &hyperlog::dimreg, Release());
    m.def("hlog_eps_expand", &hyperlog::eps_expand, Release());
}
