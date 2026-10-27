// Kernel tests: interning, L0 rules (docs_external/semantics.md §4), canonical order,
// FacetIR and Mathematica I/O, polynomial layer, serialisation, numerics.
#include <catch2/catch_test_macros.hpp>

#include <thread>

#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/cbor.hpp"
#include "io/lower.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"

using namespace wolfsymb;

namespace {

Context* C() { return Context::default_context(); }
Expr S(const std::string& text) {
    ReadOptions o;
    o.ctx = C();
    return parse_text(text, "surface", o);
}
std::string surf(const Expr& e) { return print_text(e, "surface"); }
std::string core(const Expr& e) { return print_text(e, "core"); }

}  // namespace

TEST_CASE("interning gives pointer equality", "[ir]") {
    Expr x1 = symbol(C(), "x");
    Expr x2 = symbol(C(), "x");
    REQUIRE(x1 == x2);
    REQUIRE(symbol(C(), "x", kPositive) != x1);
    REQUIRE(symbol(C(), "x", kPositive | kReal) == symbol(C(), "x", kPositive));
    REQUIRE(S("x + y") == S("y + x"));
    REQUIRE(S("(x + 1)^2") == S("(1 + x)^2"));
}

TEST_CASE("nodes are freed when unreferenced", "[ir]") {
    size_t before = C()->live_nodes();
    {
        Expr e = S("qq1^7 + sin(qq2 * qq3) + 17/19");
        REQUIRE(C()->live_nodes() > before);
    }
    REQUIRE(C()->live_nodes() == before);
}

TEST_CASE("deep DAGs are destroyed without recursion", "[ir]") {
    Expr x = symbol(C(), "x");
    Expr e = x;
    for (int i = 0; i < 200000; ++i) e = call(C()->function("deep", 1), {e}, C());
    e = Expr();
    SUCCEED();
}

TEST_CASE("Add L0", "[l0]") {
    REQUIRE(S("x + x") == S("2*x"));
    REQUIRE(S("x - x") == S("0"));
    REQUIRE(S("1 + x + 2") == S("x + 3"));
    REQUIRE(S("2*(x + y)") != S("2*x + 2*y"));      // products never distribute
    REQUIRE(S("x + 2*(x + y)") == S("3*x + 2*y"));  // sums flatten numeric multiples of sums
    REQUIRE(S("(x + y) - (x + y)") == S("0"));
    REQUIRE(S("(2*(x - 1))*(x + 1)") == S("2*((x - 1)*(x + 1))"));  // independent of grouping
    REQUIRE(S("(x + y) + (x - y)") == S("2*x"));
    REQUIRE(S("x*y + y*x") == S("2*x*y"));
    REQUIRE(S("x + I*x") == S("(1 + I)*x"));
}

TEST_CASE("Mul L0", "[l0]") {
    REQUIRE(S("x*x") == S("x^2"));
    REQUIRE(S("x^a * x^b") == S("x^(a + b)"));
    REQUIRE(S("x^a * x^(-a)") == S("1"));
    REQUIRE(S("0 * x") == S("0"));
    REQUIRE(S("2 * 3 * x") == S("6 * x"));
    REQUIRE(S("I * I") == S("-1"));
    REQUIRE(S("exp(a) * exp(b)") == S("exp(a + b)"));
    REQUIRE(S("exp(x) * exp(-x)") == S("1"));
    REQUIRE(S("2 * exp(1)") == mul(integer(C(), 2), constant(C(), ConstantId::E)));
    REQUIRE_FALSE(has_kind(S("exp(1) * x * exp(1)^0"), Kind::Constant));
    REQUIRE(S("(x + y) * (x + y)") == S("(x + y)^2"));  // no expansion at L0
    REQUIRE(S("x*(y + 1)") != S("x*y + x"));
}

TEST_CASE("Pow L0", "[l0]") {
    REQUIRE(S("x^0") == S("1"));
    REQUIRE(S("x^1") == S("x"));
    REQUIRE(S("1^x") == S("1"));
    REQUIRE(S("2^10") == S("1024"));
    REQUIRE(S("(2/3)^-2") == S("9/4"));
    REQUIRE(S("I^3") == S("-I"));
    REQUIRE(S("(x^2)^3") == S("x^6"));
    REQUIRE(S("(x^(1/2))^(2/3)") == S("x^(1/3)"));
    REQUIRE(S("(x^2)^(1/2)") != S("x"));          // never simplified
    REQUIRE(S("(x*y)^2") == S("x^2*y^2"));
    REQUIRE(S("(x*y)^(1/2)") != S("x^(1/2)*y^(1/2)"));
    REQUIRE(S("(4*x)^(1/2)") == S("2*x^(1/2)"));   // positive coefficient pulled out
    REQUIRE(S("exp(x)^2") == S("exp(2*x)"));
    REQUIRE(S("exp(1)^x") == S("exp(x)"));
}

TEST_CASE("numeric powers with a common symbolic exponent merge as in Mathematica", "[l0]") {
    // Mathematica 15.0.1: 2^x 3^x = 6^x, 2^I 3^I = 6^I, (2/3)^x 3^x = 2^x, 2^x 4^x = 8^x, 2^(x y) 3^(x y) = 6^(x y)
    REQUIRE(S("2^x*3^x") == S("6^x"));
    REQUIRE(S("2^I*3^I") == S("6^I"));
    REQUIRE(S("(2/3)^x*3^x") == S("2^x"));
    REQUIRE(S("2^x*5^x*7^x") == S("70^x"));
    REQUIRE(S("2^x*4^x") == S("8^x"));
    REQUIRE(S("2^(x*y)*3^(x*y)") == S("6^(x*y)"));
    REQUIRE(S("2^x*3^x*x^x") == S("6^x*x^x"));
    REQUIRE(S("2^x*(-3)^x") == S("(-6)^x"));
    REQUIRE(S("(1/2)^x*2^x") == S("1"));
    REQUIRE(S("2^x*3^x/6^x") == S("1"));
    REQUIRE(S("2^(x+1)*3^(x+1)") == S("6^(x+1)"));
    // not merged: different exponents, symbolic bases, two negative bases
    REQUIRE(S("2^x*3^y") != S("6^x"));
    REQUIRE(S("2^x*3^(2*x)") != S("6^(2*x)"));
    REQUIRE(S("x^n*y^n") != S("(x*y)^n"));
    REQUIRE(S("(-2)^x*(-3)^x") != S("6^x"));
    // the sign of the exponent orients rational bases: 2^(-x) 3^x = (3/2)^x, (1/2)^n = 2^(-n)
    REQUIRE(S("2^(-x)*3^x") == S("(3/2)^x"));
    REQUIRE(S("(1/2)^n") == S("2^(-n)"));
    REQUIRE(S("(2/3)^(-n)") == S("(3/2)^n"));
    REQUIRE(S("(1/3)^x*2^x") == S("(2/3)^x"));
    // numeric non-rational bases: ((1+Sqrt[5])/2)^n stays one power, 2^n (1+Sqrt[5])^n merges
    REQUIRE(S("(1/2)^n*(1+sqrt(5))^n") == S("((1+sqrt(5))/2)^n"));
    REQUIRE(S("((1+sqrt(5))/2)^n").kind() == Kind::Pow);
    REQUIRE(S("2^n*(1+sqrt(5))^n") == S("(2*(1+sqrt(5)))^n"));
    REQUIRE(S("2^x*pi^x") == S("(2*pi)^x"));
    REQUIRE(S("sqrt(3)*sqrt(pi)") == S("sqrt(3*pi)"));
    REQUIRE(S("sqrt(2)*sqrt(1+sqrt(5))") == S("sqrt(2*(1+sqrt(5)))"));
    // a product raised to a symbolic power: numeric content is separated from the symbolic factors
    REQUIRE(S("(2*x)^n") == S("2^n*x^n"));
    REQUIRE(S("(x/2)^n") == S("2^(-n)*x^n"));
    REQUIRE(S("(2*(1+x))^n") == S("2^n*(1+x)^n"));
    REQUIRE(S("(3*x*y)^n") == S("3^n*(x*y)^n"));
    REQUIRE(S("(-2*x)^n") == S("2^n*(-x)^n"));
    REQUIRE(S("(2*pi*x)^n") == S("(2*pi)^n*x^n"));
    REQUIRE(S("(2*sqrt(5)*x)^n") == S("2^n*5^(n/2)*x^n"));
    REQUIRE(S("(-x)^n").kind() == Kind::Pow);
    REQUIRE(S("(x*y)^n").kind() == Kind::Pow);
    REQUIRE(S("(-2*x)^(1/2)") == S("sqrt(2)*sqrt(-x)"));
    // numeric constants split off symbolic factors under a rational power as well, and merged powers recombine
    REQUIRE(S("(pi*x)^(1/2)") == S("pi^(1/2)*x^(1/2)"));
    REQUIRE(S("(2*pi*x)^(1/2)") == S("(2*pi)^(1/2)*x^(1/2)"));
    REQUIRE(S("2^(1/2)*(2*pi)^(1/2)") == S("2*pi^(1/2)"));
    REQUIRE(S("(2*pi)^(1/2)*pi^(1/2)") == S("2^(1/2)*pi"));
    REQUIRE(S("(3*pi)^(1/2)*3^(1/2)") == S("3*pi^(1/2)"));
    REQUIRE(S("(12*(1+sqrt(5)))^(1/2)") == S("2*(3*(1+sqrt(5)))^(1/2)"));
}

TEST_CASE("radicals are canonical", "[l0]") {
    REQUIRE(S("4^(1/2)") == S("2"));
    REQUIRE(S("8^(1/2)") == S("2*2^(1/2)"));
    REQUIRE(S("6^(1/2)") == S("2^(1/2)*3^(1/2)"));
    REQUIRE(S("2^(1/2)*2^(1/2)") == S("2"));
    REQUIRE(S("2^(3/2)") == S("2*2^(1/2)"));
    REQUIRE(S("2^(-1/2)") == S("2^(1/2)/2"));
    REQUIRE(S("(1/4)^(1/2)") == S("1/2"));
    REQUIRE(S("sqrt(12)") == S("2*sqrt(3)"));
    REQUIRE(S("sqrt(-1)") == S("I"));
    REQUIRE(S("sqrt(-4)") == S("2*I"));
    REQUIRE(S("(-1)^(3/2)") == S("-I"));
    REQUIRE(S("(-8)^(1/3)") == S("2*(-1)^(1/3)"));
    REQUIRE(S("(-1)^(1/3)*(-1)^(1/3)*(-1)^(1/3)") == S("-1"));
    REQUIRE(S("(-1)^(5/3)") == S("(-1)^(-1/3)"));
}

TEST_CASE("numeric radicals with equal exponents merge", "[l0]") {
    // Mathematica: Sqrt[2] Sqrt[3] = Sqrt[6], 2^(1/3) 3^(1/3) = 6^(1/3); the prime form is kept per exponent class.
    REQUIRE(S("2^(1/2)*3^(1/2)") == S("6^(1/2)"));
    REQUIRE(S("2^(1/2)*3^(1/2)*5^(1/2)") == S("30^(1/2)"));
    REQUIRE(S("2^(1/3)*3^(1/3)") == S("6^(1/3)"));
    REQUIRE(S("2^(1/3)*5^(1/3)*7^(1/3)") == S("70^(1/3)"));
    REQUIRE(S("6^(1/2)*10^(1/2)") == S("2*15^(1/2)"));
    REQUIRE(S("2^(1/2)*8^(1/2)") == S("4"));
    REQUIRE(S("2^(1/2)*3^(1/2)*6^(1/2)") == S("6"));
    REQUIRE(S("12^(1/2)*3^(1/2)") == S("6"));
    REQUIRE(S("(2^(1/2))^3*(3^(1/2))^3") == S("6*6^(1/2)"));
    REQUIRE(S("2^(1/2)/3^(1/2)") == S("6^(1/2)/3"));
    REQUIRE(S("2^(1/2)/6^(1/2)") == S("3^(1/2)/3"));
    REQUIRE(S("6^(1/3)*2^(1/3)") == S("2^(2/3)*3^(1/3)"));
    REQUIRE(S("2^(1/2)*2^(1/3)") == S("2^(5/6)"));
    REQUIRE(S("2^(1/2)*3^(1/2)*x") == S("6^(1/2)*x"));
    REQUIRE(S("2^(1/2)*3^(1/2)*x^(1/2)") == S("6^(1/2)*x^(1/2)"));
    // different exponents stay apart
    REQUIRE(S("2^(1/3)*3^(2/3)") != S("6^(1/3)"));
    REQUIRE(S("2^(1/2)*3^(1/3)") != S("6^(1/2)"));
    // negative bases: (-1)^q is a separate factor, never merged into the radicand
    REQUIRE(S("(-2)^(1/2)*(-3)^(1/2)") == S("-6^(1/2)"));
    REQUIRE(S("2^(1/2)*(-3)^(1/2)") == S("I*6^(1/2)"));
    REQUIRE(S("(-2)^(1/3)*3^(1/3)") == S("(-1)^(1/3)*6^(1/3)"));
    REQUIRE(S("(-2)^(1/3)*(-3)^(1/3)") == S("(-1)^(2/3)*6^(1/3)"));
}

TEST_CASE("Call L0", "[l0]") {
    REQUIRE(S("exp(0)") == S("1"));
    REQUIRE(S("log(1)") == S("0"));
    REQUIRE(S("exp(log(x))") == S("x"));
    REQUIRE(S("log(exp(x))") != S("x"));
    REQUIRE(S("sin(0)") == S("0"));
    REQUIRE(S("cos(0)") == S("1"));
    REQUIRE(S("Gamma(5)") == S("24"));
    REQUIRE(symbol(C(), "gamma").kind() == Kind::Symbol);  // a Greek symbol, not the function
    REQUIRE(S("zeta(2)") != S("pi^2/6"));  // no evaluation
    REQUIRE(S("sin(-x)") == S("-sin(x)"));
    REQUIRE(S("cos(-x)") == S("cos(x)"));
    REQUIRE(S("atan(1 - x)") == S("-atan(x - 1)"));
    REQUIRE(S("sinh(-2*x*y)") == S("-sinh(2*x*y)"));
    REQUIRE(S("log(1/4)") == S("-log(4)"));
    REQUIRE(S("sin(pi)") == S("0"));
    REQUIRE(S("cos(pi)") == S("-1"));
    REQUIRE(S("sin(pi/6)") == S("1/2"));
    REQUIRE(S("cos(5*pi/4)") == S("-sqrt(2)/2"));
    REQUIRE(S("sin(-7*pi/3)") == S("-sqrt(3)/2"));
    REQUIRE(S("tan(pi/3)") == S("sqrt(3)"));
    REQUIRE(S("tan(pi/2)") != S("0"));  // undefined: left alone
    REQUIRE(S("exp(I*pi)") == S("-1"));
    REQUIRE(S("exp(3*I*pi/2)") == S("-I"));
    REQUIRE(S("sin(pi/5)") != S("0"));  // no closed form in the table: left alone
    REQUIRE(S("log(6)") != S("log(2) + log(3)"));  // no log expansion
    REQUIRE_THROWS_AS(S("sin(x, y)"), ArityError);
}

TEST_CASE("errors", "[l0]") {
    REQUIRE_THROWS_AS(S("1/0"), DivisionByZeroError);
    REQUIRE_THROWS_AS(S("0^-1"), DivisionByZeroError);
    REQUIRE_THROWS_AS(S("x + 0.5"), ExactnessError);
    REQUIRE_THROWS_AS(symbol(C(), "a_b"), DeclarationConflictError);
    REQUIRE_THROWS_AS(symbol(C(), "I"), DeclarationConflictError);
    REQUIRE_THROWS_AS(symbol(C(), "x", kPositive | kNegative), AssumptionError);
    // a function is identified by name and arity: ff/1 and ff/2 coexist
    REQUIRE(C()->function("ff", 1) != C()->function("ff", 2));
    REQUIRE(C()->function("ff", 1) == C()->function("ff", 1));
    REQUIRE_THROWS_AS(C()->function("sin", 2), DeclarationConflictError);
    REQUIRE_THROWS_AS(S("int[x : 0..1](x)"), UnsupportedInterchangeError);
}

TEST_CASE("L0 is idempotent", "[l0]") {
    for (const char* t : {"x + 2*y - 3/4*x^2*sin(z)", "(1 + x)^2 * (1 + x)^-3 * exp(a) * exp(-2*a)",
                          "8^(1/3) * 3^(1/2) * (2 + I)*x", "sqrt(x*y)*sqrt(2*x)"}) {
        Expr e = S(t);
        REQUIRE(canonical(e) == e);
        REQUIRE(S(surf(e)) == e);
        ReadOptions o;
        o.ctx = C();
        REQUIRE(parse_text(core(e), "core", o) == e);
    }
}

TEST_CASE("canonical order is deterministic", "[order]") {
    REQUIRE(surf(S("x^2 + y + x + 1 + x*y")) == "x^2 + x * y + x + y + 1");
    REQUIRE(surf(expand(S("(x + y)^3"))) == "x^3 + 3 * x^2 * y + 3 * x * y^2 + y^3");
    REQUIRE(surf(S("1 - x")) == "1 - x");
    REQUIRE(surf(S("-x - 1")) == "-x - 1");
    REQUIRE(core(S("3*x - y/2")) == "(+ (* 3 x) (* -1/2 y))");
    REQUIRE(surf(S("3*x - y/2")) == "3 * x - y / 2");
}

TEST_CASE("FacetIR projections round-trip", "[facet]") {
    Expr e = S("1/2 + sin(pi*x)^2 - 3*I*y/z + diff[x](h(x, y)) + EulerGamma");
    ReadOptions o;
    o.ctx = C();
    for (const char* p : {"surface", "strict", "core", "object"}) {
        INFO(p << ": " << print_text(e, p));
        REQUIRE(parse_text(print_text(e, p), p, o) == e);
    }
    REQUIRE(core(S("x + 1")) == "(+ x 1)");  // matches FacetIR's own example
    REQUIRE(print_text(S("x^2"), "object") ==
            R"({"head":"^","args":[{"atom":"sym","value":"x"},{"atom":"int","value":"2"}]})");
    REQUIRE(print_text(S("3/4"), "strict") == "rat(3, 4)");
    REQUIRE(S("x # comment\n + 1") == S("x + 1"));
    REQUIRE(S("x #| block #| nested |# |# + 1") == S("x + 1"));
    REQUIRE(S("g2{a, b}") == S("g2(a, b)"));
    REQUIRE(S("x -1") == S("x - 1"));
}

TEST_CASE("Facet unary minus binds below ^", "[facet]") {
    // FacetIR §5.2 (amendment 2026-10-24): prefix minus at precedence 65, so -x^2 is -(x^2).
    REQUIRE(S("-x^2") == S("-1 * x^2"));
    REQUIRE(S("(-x)^2") == S("x^2"));
    REQUIRE(S("-2^2") == S("-4"));
    REQUIRE(S("(-2)^2") == S("4"));
    REQUIRE(S("2^-1") == S("1/2"));
    REQUIRE(S("2^-x^2") == S("2^(-(x^2))"));
    REQUIRE(S("-a*b") == S("-1*a*b"));
    REQUIRE(S("a + b - c") == S("a + b + (-1)*c"));
    REQUIRE(surf(S("-(x^2) + y")) == "y - x^2");
    REQUIRE(core(S("-x^2")) == core(S("-(x^2)")));
    // printed forms read back to the same tree
    for (const char* t : {"-x^2", "(-x)^2", "-(a + b)", "(-2)^3", "2^-1", "-a * b"}) {
        auto tree = wolfsymb::facet::read_surface(t);
        INFO(t);
        REQUIRE(wolfsymb::facet::same_tree(wolfsymb::facet::read_surface(wolfsymb::facet::print_surface(tree)), tree));
    }
}

TEST_CASE("Facet juxtaposition, primes, diff orders, /. and //", "[facet]") {
    // FacetIR §5.5: implicit multiplication at the precedence of '*'
    REQUIRE(S("2 x") == S("2*x"));
    REQUIRE(S("2x") == S("2*x"));
    REQUIRE(S("a b c") == S("a*b*c"));
    REQUIRE(S("1/2 g t^2") == S("g*t^2/2"));
    REQUIRE(S("x sin(y)") == S("x*sin(y)"));
    REQUIRE(S("(a + b)(c - d)") == S("(a + b)*(c - d)"));
    REQUIRE(S("2 x^2 - 3 x + 1") == S("2*x^2 - 3*x + 1"));
    REQUIRE(S("-x y") == S("-1*x*y"));
    REQUIRE(S("f (x)") == S("f*x"));          // a space before '(' makes a product
    REQUIRE(S("x2 y") == S("x2*y"));          // digits continue identifiers
    REQUIRE_THROWS(S("\"s\" x"));
    // primes and diff orders (§5.4.4)
    REQUIRE(S("u'(x)") == S("diff[x](u(x))"));
    REQUIRE(S("u''(x) + u(x)") == S("diff[x, x](u(x)) + u(x)"));
    REQUIRE(S("diff[x : 2](x^4)") == S("12*x^2"));
    REQUIRE(S("diff[x : 2, y](x^3 y^2)") == S("12*x*y"));
    REQUIRE(S("diff[x : 0](x^4)") == S("x^4"));
    REQUIRE_THROWS(S("u'(x, y)"));
    // substitution and application (§5.4.10)
    REQUIRE(S("x^2 + y /. x -> 3") == S("9 + y"));
    REQUIRE(S("x + y /. list(x -> y, y -> x)") == S("x + y"));
    REQUIRE(S("x^2 /. x -> 3 // sqrt") == S("3"));
    REQUIRE(wolfsymb::facet::print_core(wolfsymb::facet::read_surface("(x + 1)^2 // expand")) == "(// (^ (+ x 1) 2) expand)");
    REQUIRE(wolfsymb::facet::print_core(wolfsymb::facet::read_surface("a := e /. x -> 1")) == "(:= a (/. e (-> x 1)))");
    REQUIRE(wolfsymb::facet::print_core(wolfsymb::facet::read_surface("e /. x -> 1 = 0")) == "(= (/. e (-> x 1)) 0)");
    REQUIRE(wolfsymb::facet::print_core(wolfsymb::facet::read_surface("s |-> e /. x -> s")) == "(lam (binder s _) (/. e (-> x s)))");
    REQUIRE(wolfsymb::facet::print_core(wolfsymb::facet::read_surface("(x, y) |-> x y")) ==
            "(lam (binder x _) (binder y _) (* x y))");
    REQUIRE(wolfsymb::facet::print_surface(wolfsymb::facet::read_surface("(x, y) |-> x + y")) == "(x, y) |-> x + y");
}

TEST_CASE("derivatives", "[diff]") {
    Expr x = symbol(C(), "x");
    REQUIRE(diff(S("x^3"), x) == S("3*x^2"));
    REQUIRE(diff(S("sin(x)*cos(x)"), x) == S("cos(x)^2 - sin(x)^2"));
    REQUIRE(diff(S("exp(x^2)"), x) == S("2*x*exp(x^2)"));
    REQUIRE(diff(S("x^x"), x) == S("x^x*(log(x) + 1)"));
    REQUIRE(diff(S("log(x)"), x, 2) == S("-1/x^2"));
    Expr d = diff(S("f(x^2)"), x);
    REQUIRE(surf(d) == "2 * x * f'(x^2)");                 // a derivative head at a point prints with a prime
    REQUIRE(diff(S("h(x, y)"), x) == S("diff[x](h(x, y))"));
    REQUIRE(to_mathematica(diff(S("h(x, y)"), x, 2)) == "Derivative[2, 0][h][x, y]");
}

TEST_CASE("expand", "[poly]") {
    REQUIRE(expand(S("(x + 1)^2")) == S("x^2 + 2*x + 1"));
    REQUIRE(expand(S("(x + y)*(x - y)")) == S("x^2 - y^2"));
    REQUIRE(expand(S("(x + I)*(x - I)")) == S("x^2 + 1"));
    REQUIRE(expand(S("(1 + I)^4")) == S("-4"));
    REQUIRE(expand(S("(x + 1/x)^2")) == S("x^2 + 2 + x^-2"));
    REQUIRE(expand(S("(x + y)/z")) == S("x/z + y/z"));
    REQUIRE(expand(S("(sqrt(2) + 1)^2")) == S("3 + 2*sqrt(2)"));
    REQUIRE(expand(S("sin(x)*(sin(x) + 1)")) == S("sin(x)^2 + sin(x)"));
    REQUIRE(expand(S("(a + b)^2/(c + d)")) == S("a^2/(c + d) + 2*a*b/(c + d) + b^2/(c + d)"));
    Budget b;
    b.max_terms = 100;
    REQUIRE_THROWS_AS(expand(S("(a + b + c + d)^20"), b), ExpansionBudgetExceeded);
}

TEST_CASE("together, cancel, fraction, factor", "[poly]") {
    REQUIRE(cancel(S("(x^2 - 1)/(x - 1)")) == S("x + 1"));
    REQUIRE(together(S("1/x + 1/y")) == S("(x + y)/(x*y)"));
    REQUIRE(together(S("1/(x + I) + 1/(x - I)")) == S("2*x/(x^2 + 1)"));
    REQUIRE(together(S("(x^2 + 1)/(x + I)")) == S("x - I"));
    REQUIRE(together(S("x/2")) == S("x/2"));
    auto [n, d] = fraction(S("(x + 1)/y"));
    REQUIRE(n == S("x + 1"));
    REQUIRE(d == S("y"));
    auto [n2, d2] = fraction(S("x/2"));
    REQUIRE(n2 == S("x"));
    REQUIRE(d2 == S("2"));
    REQUIRE(factor(S("x^2 - y^2")) == S("(x - y)*(x + y)"));
    REQUIRE(surf(factor(S("2*x^2 - 2"))) == surf(S("2*(x - 1)*(x + 1)")));
    REQUIRE(gcd_poly(S("x^2 - 1"), S("x - 1")) == S("x - 1"));
    REQUIRE(coeff(S("3*x^2 + 2*x"), S("x^2")) == S("3"));
    REQUIRE(coeff(S("(x + y)^2"), S("x")) == S("2*y"));
    REQUIRE(degree(S("x^3 + x"), symbol(C(), "x")) == 3);
}

TEST_CASE("serialisation round-trips and is deterministic", "[cbor]") {
    Expr e = S("(x + 1)^2 * sin(x + 1) + fderiv(f, seq{1}, x^2) + 123456789012345678901234567890/7 - I*y");
    std::string a = serialize(e);
    REQUIRE(deserialize(a) == e);
    REQUIRE(serialize(deserialize(a)) == a);
    REQUIRE_THROWS_AS(deserialize(a.substr(0, a.size() - 3)), DeserializationError);
    REQUIRE_THROWS_AS(deserialize(std::string("\x9f\xff")), DeserializationError);
}

TEST_CASE("Mathematica bridge", "[mma]") {
    ReadOptions o;
    o.ctx = C();
    Expr e = S("1/2 + x^2*sin(pi*y)/sqrt(z) - 3*I + exp(x)");
    REQUIRE(from_mathematica(to_mathematica(e), o) == e);
    REQUIRE(from_mathematica(to_mathematica(e, true), o) == e);
    REQUIRE(from_mathematica("2 x Sin[x]^2 + E^x - Rational[1, 3] + Complex[0, 2]", o) ==
            S("2*x*sin(x)^2 + exp(x) - 1/3 + 2*I"));
    REQUIRE(from_mathematica("Derivative[1][f][x^2] (* comment *)", o) == S("fderiv(f, seq{1}, x^2)"));
    REQUIRE(to_mathematica(S("x^(1/2) + pi")) == "Pi + Sqrt[x]");
}

TEST_CASE("numerical evaluation", "[numeric]") {
    BallResult r = evaluate_arb(S("pi"), 30);
    REQUIRE(r.real.substr(0, 12) == "3.1415926535");
    REQUIRE(evaluate_arb(S("exp(I*pi) + 1"), 20).radius < 1e-15);
    REQUIRE(evaluate_arb(S("zeta(2) - pi^2/6"), 25).radius < 1e-20);
    REQUIRE_THROWS_AS(evaluate_arb(S("x"), 10), UnsupportedDomainError);
}

TEST_CASE("concurrent interning and release are consistent", "[threads]") {
    // Threads build, compare and drop the same expressions; the dying-node
    // path of the interning tables is exercised heavily.
    auto work = [](int seed, std::string* out) {
        ReadOptions o;
        o.ctx = C();
        std::string acc;
        for (int round = 0; round < 40; ++round) {
            Expr e = expand(parse_text("(x + y + " + std::to_string((seed + round) % 5) + ")^6", "surface", o));
            Expr t = together(parse_text("1/(x + 1) + 1/(y + I)", "surface", o));
            acc = serialize(add(e, t));
        }
        *out = acc;
    };
    std::vector<std::string> results(8);
    std::vector<std::thread> threads;
    for (int i = 0; i < 8; ++i) threads.emplace_back(work, 0, &results[i]);
    for (auto& t : threads) t.join();
    for (auto& r : results) REQUIRE(r == results[0]);
}
