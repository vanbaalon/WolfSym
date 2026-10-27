// Exact algebraic numbers (cpp/algebraic): root order, arithmetic, minimal polynomials, printers, CBOR.
#include <catch2/catch_test_macros.hpp>

#include "algebraic/algebraic.hpp"
#include "core/error.hpp"

using namespace wolfsymb;
using namespace wolfsymb::algebraic;

namespace {
using V = std::vector<std::string>;
AlgNum R(const V& c, long k) { return AlgNum::from_root(c, k); }
}  // namespace

TEST_CASE("algebraic: root order of x^5 - x + 1 and x^3 + x + 1", "[algebraic]") {
    V q5{"1", "-1", "0", "0", "0", "1"};
    AlgNum r1 = R(q5, 1);
    CHECK(r1.is_real());
    CHECK(r1.sign() < 0);                    // the only real root is about -1.1673
    for (long k = 2; k <= 5; ++k) CHECK(!R(q5, k).is_real());
    CHECK(R(q5, 2).conj().equals(R(q5, 3)));  // consecutive conjugates
    CHECK(R(q5, 4).conj().equals(R(q5, 5)));
    CHECK(R(q5, 2).im().sign() < 0);          // negative imaginary part first
    CHECK(R(q5, 3).im().sign() > 0);
    CHECK(R(q5, 2).re().compare_real(R(q5, 4).re()) <= 0);
    for (long k = 1; k <= 5; ++k) CHECK(R(q5, k).index() == k);
    V c3{"1", "1", "0", "1"};
    CHECK(R(c3, 1).is_real());
    CHECK(R(c3, 2).im().sign() < 0);
    CHECK_THROWS_AS(R(c3, 4), UnsupportedDomainError);
    CHECK_THROWS_AS(R(c3, 0), UnsupportedDomainError);
}

TEST_CASE("algebraic: real roots increase", "[algebraic]") {
    V p{"-6", "11", "-6", "1"};  // (x-1)(x-2)(x-3): reducible, distinct roots counted in order
    CHECK(R(p, 1).equals(AlgNum::from_integer(1)));
    CHECK(R(p, 3).equals(AlgNum::from_integer(3)));
    V c{"-1", "-3", "0", "1"};  // x^3 - 3x - 1 : three real roots
    CHECK(R(c, 1).compare_real(R(c, 2)) < 0);
    CHECK(R(c, 2).compare_real(R(c, 3)) < 0);
}

TEST_CASE("algebraic: arithmetic identities", "[algebraic]") {
    AlgNum s2 = AlgNum::from_integer(2).sqrt(), s3 = AlgNum::from_integer(3).sqrt();
    AlgNum s = s2.add(s3);
    CHECK(s.minimal_polynomial() == V{"1", "0", "-10", "0", "1"});
    CHECK(s2.mul(s2).equals(AlgNum::from_integer(2)));
    CHECK(s.sub(s3).equals(s2));
    CHECK(s2.sub(s2).is_zero());
    CHECK(s.div(s).equals(AlgNum::from_integer(1)));
    CHECK(s2.pow_integer(-2).equals(AlgNum::from_rational("1", "2")));
    CHECK(AlgNum::from_integer(2).pow_rational(1, 3).pow_integer(3).equals(AlgNum::from_integer(2)));
    CHECK(AlgNum::from_integer(8).pow_rational(2, 3).equals(AlgNum::from_integer(4)));
    CHECK(AlgNum::imaginary_unit().mul(AlgNum::imaginary_unit()).equals(AlgNum::from_integer(-1)));
    // root(x^2 - 2, 2) = sqrt(2)
    CHECK(R(V{"-2", "0", "1"}, 2).equals(s2));
    CHECK(R(V{"-2", "0", "1"}, 1).equals(s2.neg()));
    CHECK_THROWS_AS(s.div(AlgNum::from_integer(0)), DivisionByZeroError);
    CHECK_THROWS_AS(AlgNum::from_integer(0).inv(), DivisionByZeroError);
}

TEST_CASE("algebraic: sign, comparison, re/im", "[algebraic]") {
    AlgNum phi = AlgNum::from_integer(5).sqrt().add(AlgNum::from_integer(1)).div(AlgNum::from_integer(2));
    CHECK(phi.sign() == 1);
    CHECK(phi.compare_real(AlgNum::from_rational("1618033988", "1000000000")) == 1);
    CHECK(phi.compare_real(AlgNum::from_rational("1618033989", "1000000000")) == -1);
    AlgNum z = AlgNum::imaginary_unit().add(AlgNum::from_integer(1));
    CHECK(z.re().equals(AlgNum::from_integer(1)));
    CHECK(z.im().equals(AlgNum::from_integer(1)));
    CHECK_THROWS_AS(z.sign(), UnsupportedDomainError);
    CHECK(z.mul(z.conj()).equals(AlgNum::from_integer(2)));
}

TEST_CASE("algebraic: degree limit", "[algebraic]") {
    AlgNum a = R(V{"1", "-1", "0", "0", "0", "1"}, 1), b = R(V{"1", "1", "0", "1"}, 1);
    CHECK(a.mul(b).degree() == 15);
    CHECK_THROWS_AS(a.mul(b, 10), UnsupportedDomainError);
}

TEST_CASE("algebraic: enclosure", "[algebraic]") {
    Enclosure e = AlgNum::from_integer(2).sqrt().enclosure(30);
    CHECK(e.real.substr(0, 12) == "1.4142135623");
    CHECK(e.radius < 1e-30);
    CHECK(e.imag == "0");
    Enclosure c = R(V{"1", "1", "0", "1"}, 2).enclosure(20);
    CHECK(c.imag_d < 0);
    CHECK(std::abs(c.real_d - 0.3411639019140099) < 1e-12);
}

TEST_CASE("algebraic: printers", "[algebraic]") {
    AlgNum a = R(V{"1", "-1", "0", "0", "0", "1"}, 1);
    CHECK(a.to_facet() == "root(x^5 - x + 1, 1)");
    CHECK(a.to_mathematica() == "Root[#^5-#+1&, 1]");
    CHECK(AlgNum::from_rational("3", "6").to_facet() == "1/2");
    CHECK(R(V{"-2", "0", "3"}, 2).to_facet() == "root(3*x^2 - 2, 2)");
}

TEST_CASE("algebraic: CBOR round trip", "[algebraic]") {
    for (long k = 1; k <= 5; ++k) {
        AlgNum a = R(V{"1", "-1", "0", "0", "0", "1"}, k);
        AlgNum b = AlgNum::from_cbor(a.to_cbor());
        CHECK(a.equals(b));
        CHECK(b.index() == k);
    }
    CHECK(AlgNum::from_cbor(AlgNum::from_rational("-7", "3").to_cbor()).equals(AlgNum::from_rational("-7", "3")));
    CHECK_THROWS_AS(AlgNum::from_cbor("garbage"), DeserializationError);
    std::string good = R(V{"-2", "0", "1"}, 2).to_cbor();
    CHECK_THROWS_AS(AlgNum::from_cbor(good.substr(0, good.size() - 1)), DeserializationError);
}

TEST_CASE("algebraic: polynomial evaluation in the field", "[algebraic]") {
    V q5{"1", "-1", "0", "0", "0", "1"};
    std::vector<std::pair<std::string, std::string>> p{{"1", "1"}, {"-1", "1"}, {"0", "1"}, {"0", "1"}, {"0", "1"}, {"1", "1"}};
    for (long k = 1; k <= 5; ++k) CHECK(R(q5, k).evaluate_rational_poly(p).is_zero());
    AlgNum s2 = AlgNum::from_integer(2).sqrt();
    CHECK(s2.evaluate_rational_poly({{"-2", "1"}, {"0", "1"}, {"1", "1"}}).is_zero());
    CHECK(s2.evaluate_rational_poly({{"1", "2"}, {"1", "3"}}).equals(
        AlgNum::from_rational("1", "2").add(s2.div(AlgNum::from_integer(3)))));
}
