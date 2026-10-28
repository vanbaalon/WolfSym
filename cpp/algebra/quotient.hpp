// Commutative quotient rings and algebraic extensions (V1 §5.5).
//
// A quotient ring K[x1, ..., xn] / (relations) over the coefficient field
// K = Q(i)(parameters): every symbol or atom that is not a generator is a
// parameter, so dividing by g or by (u + i/2) is allowed. Normal forms come
// from a reduced Groebner basis computed by fraction-free Buchberger on
// FLINT polynomials; the normal form of an element is unique, so reduce()
// returns a canonical expression and equality in the ring is decidable.
#pragma once

#include <optional>
#include <string>
#include <vector>

#include "expr/expr.hpp"
#include "series/series.hpp"

namespace wolfsymb {

enum class MonomialOrder { Lex, DegLex, DegRevLex };
MonomialOrder monomial_order_from_name(const std::string& name);  // "lex" | "deglex" | "degrevlex"

// Groebner engine: "auto" (F4 for coefficients in Q(i), the generic Buchberger over
// Q(i)(parameters) with parameters), "f4" (also parameters, through the block order
// generators >> parameters; can be much larger), or "buchberger" (always generic).
void set_groebner_engine(const std::string& name);
std::string groebner_engine();

// The reduced basis of a small system with rational coefficients by Buchberger's algorithm,
// each element monic, when it finishes within `units` reduction steps and pairs (polynomials of
// at most max_terms terms); nullopt otherwise. For tiny inputs this beats the multi-modular F4
// driver, whose fixed cost is several prime images.
std::optional<std::vector<Expr>> groebner_basis_small(const std::vector<Expr>& polys, const std::vector<Expr>& gens,
                                                      MonomialOrder order, long units, long max_terms);

class QuotientRing {
public:
    // Relations are expressions equal to zero; they must be polynomial in the
    // generators (parameters may appear in denominators). The first
    // generator is the most significant in the monomial order.
    QuotientRing(std::vector<Expr> generators, std::vector<Expr> relations, MonomialOrder order = MonomialOrder::Lex);
    // With a Groebner basis computed elsewhere (msolve, Singular): it is made
    // minimal and interreduced, and every relation must reduce to zero
    // modulo it; that it generates no more than the relations is trusted.
    QuotientRing(std::vector<Expr> generators, std::vector<Expr> relations, std::vector<Expr> trusted_basis,
                 MonomialOrder order);

    const std::vector<Expr>& generators() const { return gens_; }
    const std::vector<Expr>& relations() const { return relations_; }
    // Reduced Groebner basis over K: primitive polynomials, leading terms first.
    const std::vector<Expr>& basis() const { return basis_; }
    MonomialOrder order() const { return order_; }
    bool trivial() const { return trivial_; }  // the ideal is the whole ring (1 = 0)

    // Finite K-dimension and monomial basis when the quotient is zero-dimensional.
    std::optional<long> dimension() const;
    std::vector<Expr> standard_monomials() const;  // throws if not zero-dimensional

    // Canonical normal form: numerator reduced modulo the basis, over a
    // denominator in the parameters only (real, primitive, positive leading
    // coefficient). Denominators involving generators are inverted in the
    // ring for zero-dimensional quotients and bases of the form x_i - f (pure
    // elimination); a non-invertible denominator raises DivisionByZeroError.
    // In other quotients the result is reduced numerator over reduced
    // denominator, which is not canonical (use is_zero for equality).
    Expr reduce(const Expr& e) const;
    // Zero test; for fractions in quotients that are neither zero-dimensional
    // nor elimination-type, through the numerator (a / b = 0 iff a is in the
    // ideal, b assumed not a zero divisor).
    bool is_zero(const Expr& e) const;
    Expr inverse(const Expr& e) const;

    // Minimal polynomial of e over K in the variable `t` (zero-dimensional
    // quotients), monic up to clearing parameter denominators.
    Expr minimal_polynomial(const Expr& e, const Expr& t) const;

    // A root of the generator's minimal polynomial as a series in `var`
    // (a parameter) at `point` (or at infinity), selected by its leading
    // behaviour `leading` (for example u/g), through exponent `order`.
    SeriesResult branch(const Expr& gen, const Expr& var, const Expr& point, bool at_infinity,
                        const Expr& leading, const Num& order) const;

    // Series of a ring element with each listed generator replaced by the
    // selected branch. Precision is certified: the branch truncations are
    // lengthened until the requested coefficients no longer depend on them.
    SeriesResult series(const Expr& e, const Expr& var, const Expr& point, bool at_infinity, const Num& order,
                        const std::vector<std::pair<Expr, Expr>>& branches) const;

private:
    static bool is_zero_expr(const Expr& e);
    std::vector<Expr> gens_, relations_, basis_;
    MonomialOrder order_;
    bool trivial_ = false;
    bool elimination_ = false;  // every basis element is lc*x_i - tail, tail free of leading generators
    std::vector<std::vector<long>> leading_;  // leading exponent vectors of the basis
};

}  // namespace wolfsymb
