// Exact algebraic numbers (core plan C1a): a thin value type over FLINT's qqbar (the minimal polynomial over Z plus
// an Arb enclosure that isolates one root), and the `root(poly, k)` normal form: an irreducible primitive integer
// polynomial with positive leading coefficient and the index k (1-based) of the number among its roots in
// Mathematica's Root order (real roots in increasing order first, then the non-real roots by real part and then
// imaginary part, so a conjugate pair is consecutive with the negative imaginary part first).
//
// Integers cross the interface as decimal strings, so any size works. Errors are the structured kernel errors.
#pragma once

#include <flint/qqbar.h>

#include <string>
#include <utility>
#include <vector>

namespace wolfsymb::algebraic {

// Largest degree a result of +, -, *, / may have before an UnsupportedDomainError (the cost of qqbar_binary_op grows
// quickly with the product of the degrees). Callers may raise it per call.
constexpr long kDefaultDegreeLimit = 512;

// A numeric enclosure: midpoint strings with `digits` significant digits, and a bound on the radius.
struct Enclosure {
    std::string real, imag;
    double real_d = 0, imag_d = 0, radius = 0;
};

class AlgNum {
public:
    AlgNum() { qqbar_init(v_); }
    AlgNum(const AlgNum& o) { qqbar_init(v_); qqbar_set(v_, o.v_); }
    AlgNum(AlgNum&& o) noexcept { qqbar_init(v_); qqbar_swap(v_, o.v_); }
    AlgNum& operator=(AlgNum o) noexcept { qqbar_swap(v_, o.v_); return *this; }
    ~AlgNum() { qqbar_clear(v_); }

    // ---- construction
    static AlgNum from_integer(long n);
    static AlgNum from_rational(const std::string& num, const std::string& den);
    static AlgNum imaginary_unit();
    // The k-th root (1-based, root order) of the integer polynomial with the given coefficients (low to high). The
    // polynomial need not be irreducible: its distinct roots are counted in root order (as Mathematica's Root does
    // after factoring). Throws UnsupportedDomainError for the zero or a constant polynomial and for k out of range.
    static AlgNum from_root(const std::vector<std::string>& coeffs, long k);
    // All distinct roots of the polynomial in root order (the k-th entry is root(k, ...)).
    static std::vector<AlgNum> all_roots(const std::vector<std::string>& coeffs);
    static std::vector<AlgNum> all_roots_uncached(const std::vector<std::string>& coeffs);
    // Rational coefficients (numerator/denominator pairs) are cleared to integers first.
    static AlgNum from_rational_poly_root(const std::vector<std::pair<std::string, std::string>>& coeffs, long k);

    // ---- arithmetic (exact). The degree of +, -, *, / results is bounded by degree_limit.
    AlgNum add(const AlgNum& o, long degree_limit = kDefaultDegreeLimit) const;
    AlgNum sub(const AlgNum& o, long degree_limit = kDefaultDegreeLimit) const;
    AlgNum mul(const AlgNum& o, long degree_limit = kDefaultDegreeLimit) const;
    AlgNum div(const AlgNum& o, long degree_limit = kDefaultDegreeLimit) const;  // DivisionByZeroError for o = 0
    // p(this) for a polynomial with rational coefficients (numerator/denominator pairs, low to high), computed in the
    // field Q(this): the result has degree at most degree() (FLINT qqbar_evaluate_fmpq_poly).
    AlgNum evaluate_rational_poly(const std::vector<std::pair<std::string, std::string>>& coeffs) const;
    AlgNum neg() const;
    AlgNum inv() const;  // DivisionByZeroError for 0
    AlgNum conj() const;
    AlgNum re() const;
    AlgNum im() const;
    AlgNum pow_integer(long n) const;                    // n < 0 needs a nonzero base
    AlgNum pow_rational(long p, long q) const;           // principal value of x^(p/q), q > 0
    AlgNum sqrt() const;                                 // principal square root

    // ---- predicates and order
    bool is_zero() const { return qqbar_is_zero(v_); }
    bool is_rational() const { return qqbar_is_rational(v_); }
    bool is_real() const { return qqbar_is_real(v_); }
    long degree() const { return qqbar_degree(v_); }
    bool equals(const AlgNum& o) const { return qqbar_equal(v_, o.v_) != 0; }
    // Sign of a real number (-1, 0, 1); throws UnsupportedDomainError for a non-real one.
    int sign() const;
    // Total order of real numbers (-1, 0, 1); throws UnsupportedDomainError if either is non-real.
    int compare_real(const AlgNum& o) const;
    // Root order (the order of the indices of `root`): real before non-real, then by real part, then imaginary part.
    int compare_root_order(const AlgNum& o) const;

    // ---- data
    // The minimal polynomial over Z (primitive, positive leading coefficient), coefficients low to high.
    std::vector<std::string> minimal_polynomial() const;
    // The 1-based index of this number among the roots of its minimal polynomial in root order.
    long index() const;
    // The rational value of a rational number (num, den); throws if not rational.
    std::pair<std::string, std::string> rational_value() const;
    Enclosure enclosure(long digits) const;

    // ---- printers
    std::string to_facet() const;          // root(x^5 - x + 1, 1); a rational as p/q
    std::string to_mathematica() const;    // Root[#^5 - # + 1 &, 1]; a rational as p/q

    // ---- serialisation: CBOR (RFC 8949) array ["wolfsymb.root", 1, index, [coefficient text...]]
    std::string to_cbor() const;
    static AlgNum from_cbor(const std::string& bytes);

    const qqbar_struct* raw() const { return v_; }

private:
    qqbar_t v_;
};

// The polynomial text "x^5 - x + 1" for integer coefficients (low to high) in the variable `var`.
std::string polynomial_text(const std::vector<std::string>& coeffs, const std::string& var);

}  // namespace wolfsymb::algebraic
