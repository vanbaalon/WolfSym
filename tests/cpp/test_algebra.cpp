// Algebras with relations: commutative quotient rings (V1 §5.5).
#include <catch2/catch_test_macros.hpp>

#include "algebra/quotient.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"

using namespace wolfsymb;

namespace {

Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
Expr V(const char* n) { return symbol(C(), n); }

}  // namespace

TEST_CASE("quotient ring: single algebraic extension", "[algebra][quotient]") {
    QuotientRing R({V("x")}, {S("x^2 - 2")});
    REQUIRE(R.basis().size() == 1);
    REQUIRE(R.dimension() == 2);
    REQUIRE(R.reduce(S("x^3")) == S("2*x"));
    REQUIRE(R.reduce(S("(x + 1)^2")) == S("2*x + 3"));
    REQUIRE(R.reduce(S("1/x")) == S("x/2"));
    REQUIRE(R.reduce(S("1/(x + 1)")) == S("x - 1"));
    REQUIRE(R.is_zero(S("x^4 - 4")));
    REQUIRE(R.minimal_polynomial(S("x + 1"), V("t")) == S("t^2 - 2*t - 1"));
}

TEST_CASE("quotient ring: Zhukovsky variables", "[algebra][quotient]") {
    QuotientRing R({V("xp"), V("xm")}, {S("g*xp^2 - (u + I/2)*xp + g"), S("g*xm^2 - (u - I/2)*xm + g")});
    REQUIRE(R.dimension() == 4);
    // x + 1/x = (u + i/2)/g on the first relation.
    REQUIRE(R.reduce(S("xp + 1/xp")) == S("(u + I/2)/g"));
    REQUIRE(R.reduce(S("xm + 1/xm")) == S("(u - I/2)/g"));
    // Canonical: equal elements have equal normal forms.
    Expr a = S("(xp - 1/xp)*(xm + 1/xm)");
    Expr b = S("(xp - 1/xp)*(u - I/2)/g");
    REQUIRE(R.reduce(a) == R.reduce(b));
    // Inverse round trip.
    Expr e = S("xp + 2*xm + u");
    REQUIRE(R.reduce(mul(e, R.inverse(e))) == S("1"));
}

TEST_CASE("quotient ring: Groebner basis and orders", "[algebra][quotient]") {
    // Twisted cubic: x^2 - y, x^3 - z.
    QuotientRing lex({V("z"), V("y"), V("x")}, {S("x^2 - y"), S("x^3 - z")});
    REQUIRE(lex.reduce(S("z - x*y")) == S("0"));
    REQUIRE(lex.reduce(S("y^2")) == S("x^4"));
    QuotientRing grevlex({V("x"), V("y"), V("z")}, {S("x^2 - y"), S("x^3 - z")}, MonomialOrder::DegRevLex);
    REQUIRE(grevlex.is_zero(S("z - x*y")));
    REQUIRE(grevlex.is_zero(S("y^3 - z^2")));
    REQUIRE_FALSE(grevlex.dimension().has_value());
    // Inconsistent relations: the zero ring.
    QuotientRing zero({V("x")}, {S("x - 1"), S("x - 2")});
    REQUIRE(zero.trivial());
    REQUIRE(zero.reduce(S("x + 5")) == S("0"));
}

TEST_CASE("quotient ring: elimination and denominators", "[algebra][quotient]") {
    // Momentum conservation: p3 = -p1 - p2.
    QuotientRing R({V("p3"), V("p1"), V("p2")}, {S("p1 + p2 + p3")});
    REQUIRE(R.reduce(S("p3^2")) == S("p1^2 + 2*p1*p2 + p2^2"));
    REQUIRE(R.reduce(S("1/(p3 + p1)")) == S("-1/p2"));
}

TEST_CASE("quotient ring: zero divisors are reported", "[algebra][quotient]") {
    QuotientRing R({V("x")}, {S("x^2 - 1")});
    REQUIRE_THROWS_AS(R.reduce(S("1/(x - 1)")), DivisionByZeroError);
    REQUIRE(R.reduce(S("1/(x + 2)")) == R.reduce(S("(2 - x)/3")));
}

TEST_CASE("quotient ring: branch series", "[algebra][quotient]") {
    QuotientRing R({V("xp")}, {S("g*xp^2 - (u + I/2)*xp + g")});
    SeriesResult s = R.branch(V("xp"), V("u"), Expr(), true, S("u/g"), Num(4));
    // xp = (u + i/2)/g - g/u + O(1/u^2) on the large branch.
    // Exponents are those of t = 1/u.
    REQUIRE(s.coefficient(Num(-1)) == S("1/g"));
    REQUIRE(s.coefficient(Num(0)) == S("I/(2*g)"));
    REQUIRE(s.coefficient(Num(1)) == S("-g"));
    SeriesResult small = R.branch(V("xp"), V("u"), Expr(), true, S("g/u"), Num(3));
    REQUIRE(small.coefficient(Num(1)) == S("g"));
    // Series of a ring element on the branch: xp + 1/xp = (u + i/2)/g exactly.
    SeriesResult t = R.series(S("xp + 1/xp"), V("u"), Expr(), true, Num(3), {{V("xp"), S("u/g")}});
    REQUIRE(together(sub(t.truncate(), S("(u + I/2)/g"))) == S("0"));
}

// ---------------------------------------------------------------- noncommutative algebras

#include "algebra/nc.hpp"

namespace {

using Fam = NCAlgebra::Family;

bool same(const NCAlgebra& A, const Terms& a, const std::string& b) {
    Terms t = A.parse(b);
    if (t.size() != a.size()) return false;
    for (size_t i = 0; i < t.size(); ++i)
        if (t[i].first != a[i].first || !A.coef_zero(A.cadd(t[i].second, A.cneg(a[i].second)))) return false;
    return true;
}

}  // namespace

TEST_CASE("Weyl algebra: normal ordering of modes", "[algebra][nc]") {
    NCAlgebra A(C(), {Fam{"ad", 1}, Fam{"a", 1}});
    A.add_relation_text("comm(a(i), ad(j)) = delta(i - j)");
    A.add_relation_text("comm(a(i), a(j)) = 0");
    A.add_relation_text("comm(ad(i), ad(j)) = 0");
    REQUIRE(same(A, A.parse("a(1)*ad(1)"), "ad(1)*a(1) + 1"));
    REQUIRE(same(A, A.parse("a(1)*ad(2)"), "ad(2)*a(1)"));
    REQUIRE(same(A, A.parse("(a(1) + ad(1))^2"), "ad(1)^2 + 2*ad(1)*a(1) + a(1)^2 + 1"));
    REQUIRE(same(A, A.parse("a(1)^2*ad(1)^2"), "ad(1)^2*a(1)^2 + 4*ad(1)*a(1) + 2"));
    REQUIRE(same(A, A.parse("a(2)*a(1)"), "a(1)*a(2)"));
    ConfluenceReport r = A.check_confluence(4, 2, false, 0);
    REQUIRE(r.confluent);
    REQUIRE(r.checked > 0);
}

TEST_CASE("Virasoro algebra with central charge", "[algebra][nc]") {
    NCAlgebra V(C(), {Fam{"L", 1}});
    V.add_relation_text("comm(L(m), L(n)) = (m - n)*L(m + n) + c/12*(m^3 - m)*delta(m + n)");
    REQUIRE(same(V, V.parse("L(2)*L(-2)"), "L(-2)*L(2) + 4*L(0) + c/2"));
    REQUIRE(same(V, V.commutator(V.parse("L(1)"), V.parse("L(-1)")), "2*L(0)"));
    // The Jacobi identity is the confluence of the exchange rules.
    ConfluenceReport r = V.check_confluence(3, 3, false, 0);
    REQUIRE(r.confluent);
    REQUIRE(r.checked == 35);  // decreasing triples of labels in [-3, 3]
}

TEST_CASE("Clifford, Grassmann and q-commuting algebras", "[algebra][nc]") {
    NCAlgebra Cl(C(), {Fam{"g0", 0}, Fam{"g1", 0}});
    Cl.add_relation_text("anticomm(g0, g0) = 2");
    Cl.add_relation_text("anticomm(g1, g1) = -2");
    Cl.add_relation_text("anticomm(g0, g1) = 0");
    REQUIRE(same(Cl, Cl.parse("g0*g0"), "1"));
    REQUIRE(same(Cl, Cl.parse("g1*g0"), "-g0*g1"));
    REQUIRE(same(Cl, Cl.parse("(g0*g1)^2"), "1"));
    REQUIRE(Cl.check_confluence(4, 0, false, 0).confluent);

    NCAlgebra G(C(), {Fam{"t1", 0}, Fam{"t2", 0}});
    G.add_relation_text("anticomm(t1, t1) = 0");
    G.add_relation_text("anticomm(t2, t2) = 0");
    G.add_relation_text("anticomm(t1, t2) = 0");
    REQUIRE(G.parse("(t1 + t2)^2").empty());
    REQUIRE(same(G, G.parse("t2*t1"), "-t1*t2"));

    NCAlgebra Q(C(), {Fam{"x", 0}, Fam{"y", 0}});
    Q.add_relation_text("y*x = q*x*y");
    REQUIRE(same(Q, Q.parse("(x + y)^2"), "x^2 + (1 + q)*x*y + y^2"));
    REQUIRE(same(Q, Q.parse("y^2*x"), "q^2*x*y^2"));
}

TEST_CASE("Lie algebra su(2): PBW basis and Casimir", "[algebra][nc]") {
    NCAlgebra A(C(), {Fam{"e", 0}, Fam{"f", 0}, Fam{"h", 0}});
    A.add_relation_text("comm(e, f) = h");
    A.add_relation_text("comm(h, e) = 2*e");
    A.add_relation_text("comm(h, f) = -2*f");
    Terms cas = A.parse("e*f + f*e + h^2/2");
    for (const char* g : {"e", "f", "h"}) REQUIRE(A.commutator(cas, A.parse(g)).empty());
    REQUIRE(same(A, A.parse("f*e"), "e*f - h"));
    REQUIRE(A.check_confluence(3, 0, false, 0).confluent);
}

TEST_CASE("Ore extensions: shift and derivative operators", "[algebra][nc]") {
    NCAlgebra Sh(C(), {Fam{"S", 0}});
    Sh.set_ore(0, V("u"), S("I"), false);
    REQUIRE(same(Sh, Sh.parse("S*u"), "(u + I)*S"));
    REQUIRE(same(Sh, Sh.parse("S*(1/u)*S"), "1/(u + I)*S^2"));
    REQUIRE(same(Sh, Sh.parse("S^2*u^2"), "(u + 2*I)^2*S^2"));

    NCAlgebra D(C(), {Fam{"D", 0}});
    D.set_ore(0, V("x"), Expr(), true);
    REQUIRE(same(D, D.parse("D*x"), "x*D + 1"));
    REQUIRE(same(D, D.parse("D^2*x^2"), "x^2*D^2 + 4*x*D + 2"));

    // Shift with its inverse.
    NCAlgebra SI(C(), {Fam{"Si", 0}, Fam{"S", 0}});
    SI.set_ore(1, V("u"), S("I"), false);
    SI.set_ore(0, V("u"), S("-I"), false);
    SI.add_relation_text("S*Si = 1");
    SI.add_relation_text("Si*S = 1");
    REQUIRE(same(SI, SI.parse("S*u*Si"), "u + I"));
}

TEST_CASE("confluence failures and bounded completion", "[algebra][nc]") {
    NCAlgebra A(C(), {Fam{"x", 0}, Fam{"y", 0}});
    A.add_relation_text("x*x = y");
    ConfluenceReport r = A.check_confluence(4, 0, false, 0);
    REQUIRE_FALSE(r.confluent);
    REQUIRE(r.failures.size() == 1);
    ConfluenceReport c = A.check_confluence(6, 0, true, 5);
    REQUIRE(c.confluent);
    REQUIRE(c.added.size() == 1);
    REQUIRE(same(A, A.parse("y*x"), "x*y"));
    REQUIRE(same(A, A.parse("x^3"), "x*y"));
}

TEST_CASE("algebra elements as expressions", "[algebra][nc]") {
    NCAlgebra A(C(), {Fam{"ad", 0}, Fam{"a", 0}});
    A.add_relation_text("comm(a, ad) = 1");
    Terms t = A.parse("a*ad*a");
    Expr e = A.to_expr(t);
    REQUIRE(e == S("ncmul(ad, a, a) + a"));
    Terms back = A.from_expr(e);
    REQUIRE(same(A, back, "a*ad*a"));
    REQUIRE(A.to_text(t) == "ad**a^2 + a");
    REQUIRE(A.to_text(t, "mathematica") == "ad**a^2 + a");
    REQUIRE_THROWS_AS(A.from_expr(S("a*ad")), UnsupportedDomainError);

    NCAlgebra P(C(), {Fam{"a", 0}}, 7);
    REQUIRE(P.parse("7*a").empty());
    REQUIRE(same(P, P.parse("8*a"), "a"));
}

#include <thread>

TEST_CASE("noncommutative algebra is safe to share between threads", "[algebra][nc][threads]") {
    NCAlgebra V(C(), {Fam{"L", 1}});
    V.add_relation_text("comm(L(m), L(n)) = (m - n)*L(m + n) + c/12*(m^3 - m)*delta(m + n)");
    Terms expect = V.parse("(L(-3) + L(1) + L(4))^3");
    std::vector<std::thread> ts;
    std::vector<int> ok(4, 0);
    for (int i = 0; i < 4; ++i)
        ts.emplace_back([&, i] {
            Terms r = V.parse("(L(-3) + L(1) + L(4))^3");
            Terms more = V.parse("L(" + std::to_string(5 + i) + ")*L(-" + std::to_string(5 + i) + ")");
            ok[i] = r.size() == expect.size() && !more.empty();
        });
    for (auto& t : ts) t.join();
    for (int v : ok) REQUIRE(v == 1);
}

#include "core/threads.hpp"

TEST_CASE("jacobian splits rows over threads with identical results", "[jacobian][threads]") {
    std::vector<Expr> vars, fs;
    for (int i = 0; i < 320; ++i) vars.push_back(V(("p" + std::to_string(i)).c_str()));
    for (int i = 0; i < 320; ++i)
        fs.push_back(add(mul(vars[i], vars[i]), mul(call(C()->builtin(Builtin::Sin), {vars[i]}, C()), vars[(i + 1) % 320])));
    int saved = get_threads();
    set_threads(1);
    auto serial = jacobian(fs, vars);
    set_threads(4);
    auto parallel = jacobian(fs, vars);
    set_threads(saved);
    REQUIRE(serial == parallel);
    REQUIRE(serial[3][3] == diff(fs[3], vars[3]));
    REQUIRE(serial[3][10] == S("0"));
}

TEST_CASE("large noncommutative products use worker threads with identical results", "[algebra][nc][threads]") {
    NCAlgebra V(C(), {Fam{"L", 1}});
    V.add_relation_text("comm(L(m), L(n)) = (m - n)*L(m + n) + c/12*(m^3 - m)*delta(m + n)");
    Terms p = V.parse("L(-3) + L(-2) + L(-1) + L(1) + L(2) + L(3)");
    int saved = get_threads();
    set_threads(1);
    Terms serial = V.pow(p, 5);
    set_threads(4);
    Terms parallel = V.pow(p, 5);
    set_threads(saved);
    REQUIRE(serial.size() == parallel.size());
    for (size_t i = 0; i < serial.size(); ++i) {
        REQUIRE(serial[i].first == parallel[i].first);
        REQUIRE(V.coef_zero(V.cadd(serial[i].second, V.cneg(parallel[i].second))));
    }
}
