// Single-valued multiple polylogarithms with arbitrary letters (cpp/polylog/svgpl).
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "core/error.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"
#include "polylog/svgpl.hpp"

using namespace wolfsymb;
using Catch::Approx;

namespace {
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = Context::default_context();
    return parse_text(text, "surface", o);
}
bool same(const Expr& a, const Expr& b) {
    Expr d = expand(sub(a, b));
    return is_zero(d) || is_zero(cancel(together(zeta_reduce(d))));
}
}  // namespace

TEST_CASE("svgpl: derivatives, primitives and the plane integral", "[svgpl]") {
    Expr z = S("z");
    CHECK(same(svg_dz(S("svmpl(z,a,b)"), z), S("svmpl(z,b)/(z-a)")));
    CHECK(same(svg_dzbar(S("svmpl(z,a)"), z), S("1/(conjugate(z)-conjugate(a))")));
    Expr f = S("svmpl(z,a,0)/(z-b)^2");
    CHECK(same(svg_dz(svg_integrate(f, z, "z"), z), f));
    const std::string q = "/(z*conjugate(z)*(z-1)*(conjugate(z)-1))";
    CHECK(same(svg_plane_integral(S("svmpl(z,0)*svmpl(z,1)" + q), z), S("4*zeta(3)")));
    CHECK_THROWS_AS(svg_plane_integral(S("1" + q), z), Error);
}

TEST_CASE("svgpl: values are invariant under a change of base point", "[svgpl]") {
    Expr z = S("z"), e = S("svmpl(z,2,-1,I)");
    Expr at = S("3/10+7/5*I");
    auto value = [&](const Expr& x) { return evaluate_arb_doubles(replace(x, z, at), 25); };
    auto v = value(e), w = value(svg_shift(e, z, S("2"), false)), u = value(svg_shift(e, z, Expr(), true));
    CHECK(v.real_d == Approx(w.real_d));
    CHECK(v.imag_d == Approx(w.imag_d));
    CHECK(v.real_d == Approx(u.real_d));
    CHECK(v.imag_d == Approx(u.imag_d));
}
