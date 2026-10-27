#include <catch2/catch_test_macros.hpp>
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "numeric/eval.hpp"
#include "physics/special.hpp"
#include "poly/poly.hpp"
using namespace wolfsymb;
namespace {
Expr P(const std::string& s) {ReadOptions o;o.ctx=Context::default_context();return parse_text(s,"surface",o);}
}
TEST_CASE("physics special heads: exact values and arity", "[physics]") {
    CHECK(P("harmonicNumber(5)")==P("137/60"));
    CHECK(P("harmonicNumber(5,2)")==P("5269/3600"));
    CHECK(P("harmonicNumber(5,-3)")==P("225"));
    CHECK(P("hurwitzZeta(0,3)")==P("-5/2"));
    CHECK(P("barnesG(5)")==P("12"));
    CHECK(P("barnesG(-4)")==P("0"));
    CHECK(P("ellipticTheta(2,q)")==P("ellipticTheta(2,0,q)"));
    CHECK_THROWS_AS(P("ellipticTheta(5,0,q)"),UnsupportedDomainError);
    CHECK_THROWS_AS(P("hurwitzZeta(x)"),ArityError);
}
TEST_CASE("physics special heads: derivatives and independent Arb values", "[physics]") {
    auto x=P("x");
    CHECK(diff(P("harmonicNumber(x)"),x)==P("polygamma(1,x+1)"));
    CHECK(diff(P("hurwitzZeta(s,x)"),x)==P("-s*hurwitzZeta(s+1,x)"));
    auto value=evaluate_arb(P("harmonicNumber(2/3,1+1/10000000000000000000000000000000000000000)"),80);
    CHECK(value.real.rfind("0.758981249114944388204171273437289309170805498034582103583426940240600368",0)==0);
    CHECK(evaluate_arb(P("ellipticTheta(3,1/3,1/5)"),30).real.rfind("1.315107238399331554130744369",0)==0);
    CHECK_THROWS_AS(evaluate_arb(P("ellipticTheta(3,1,2)"),30),UnsupportedDomainError);
}
