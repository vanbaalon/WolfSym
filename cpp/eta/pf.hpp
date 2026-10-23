// Rational functions of one variable u in partial-fraction form (ETA-1 §2.2):
//
//   R(u) = sum_k p_k u^k + sum_a sum_j c_{a,j} (u - a)^-j,
//
// with poles a at Gaussian rational points and coefficients in Q(i)(parameters)
// (expressions; numbers take a fast path, other coefficients are kept in
// together() form). The form is unique, so equality is structural; sums,
// products, shifts u -> u + d and derivatives need no polynomial gcds.
#pragma once

#include <map>
#include <vector>

#include "expr/expr.hpp"
#include "num/num.hpp"

namespace wolfsymb {

struct NumLess {
    bool operator()(const Num& a, const Num& b) const { return a.compare(b) < 0; }
};

class PF {
public:
    PF() = default;
    static PF constant(const Expr& c);
    static PF monomial(const Expr& c, long k, Context* ctx);  // c u^k (k may be negative: a pole at 0)
    static PF pole(const Expr& c, const Num& a, long j, Context* ctx);  // c (u - a)^-j, j >= 1
    // Conversion from a rational expression in u (its poles must be Gaussian rational points).
    static PF from_expr(const Expr& r, const Expr& u);
    Expr to_expr(const Expr& u) const;

    bool is_zero() const { return poly_.empty() && poles_.empty(); }
    bool is_constant() const { return poles_.empty() && poly_.size() <= 1; }
    Expr constant_term() const;  // p_0 (the constant at u = oo)

    PF operator+(const PF& o) const;
    PF& operator+=(const PF& o);  // in place; call normalize() before testing is_zero()
    void normalize() { trim(); }
    PF operator-() const;
    PF operator-(const PF& o) const { return *this + (-o); }
    PF operator*(const PF& o) const;
    PF scale(const Expr& c) const;
    PF shift(const Num& d) const;  // R(u + d)
    PF diff() const;

    bool operator==(const PF& o) const;
    bool operator!=(const PF& o) const { return !(*this == o); }

    const std::vector<Expr>& poly() const { return poly_; }
    const std::map<Num, std::vector<Expr>, NumLess>& poles() const { return poles_; }

private:
    void trim();
    Context* ctx_ = nullptr;
    std::vector<Expr> poly_;                              // p_0, p_1, ... (no trailing zeros)
    std::map<Num, std::vector<Expr>, NumLess> poles_;     // a -> c_{a,1}, c_{a,2}, ... (no trailing zeros)
};

// Coefficient arithmetic used by PF (numbers fast; parameters through together()).
Expr pf_add(const Expr& a, const Expr& b);
Expr pf_mul(const Expr& a, const Expr& b);

}  // namespace wolfsymb
