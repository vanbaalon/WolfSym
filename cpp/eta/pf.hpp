// Rational functions of one variable u in partial-fraction form (ETA-1 §2.2):
//
//   R(u) = sum_k p_k u^k + sum_a sum_j c_{a,j} (u - a)^-j,
//
// with poles a at Gaussian rational points and coefficients in Q(i)(parameters)
// (PFCoef: numbers without building expressions, other coefficients kept in together()
// form). The form is unique, so equality is structural; sums,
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

// A coefficient: a number (the fast path: no expressions are built) or a non-numeric
// expression in together() form.
class PFCoef {
public:
    PFCoef() = default;  // zero
    explicit PFCoef(const Num& n) : n_(n) {}
    static PFCoef of(const Expr& e);
    bool is_num() const { return !e_; }
    bool is_zero() const { return !e_ && n_.is_zero(); }
    const Num& num() const { return n_; }
    Expr expr(Context* ctx) const { return e_ ? e_ : number(ctx, n_); }
    PFCoef operator+(const PFCoef& o) const;
    PFCoef operator*(const PFCoef& o) const;
    PFCoef scaled(const Num& c) const;
    bool operator==(const PFCoef& o) const { return is_num() == o.is_num() && (is_num() ? n_ == o.n_ : e_ == o.e_); }
    bool operator!=(const PFCoef& o) const { return !(*this == o); }

private:
    Num n_;
    Expr e_;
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
    // Split relative to the horizontal line Im(u) = line_im ( must be real ):
    // first has polynomial part + poles with Im(a) < line_im (analytic above the line),
    // second has poles with Im(a) > line_im (analytic below the line, decaying at infinity).
    std::pair<PF, PF> split_by_im(const Num& line_im) const;

    bool operator==(const PF& o) const;
    bool operator!=(const PF& o) const { return !(*this == o); }

    // The coefficients as expressions (built on request).
    std::vector<Expr> poly() const;
    std::map<Num, std::vector<Expr>, NumLess> poles() const;

private:
    void trim();
    PF scale_c(const PFCoef& c) const;
    Context* ctx_ = nullptr;
    std::vector<PFCoef> poly_;                              // p_0, p_1, ... (no trailing zeros)
    std::map<Num, std::vector<PFCoef>, NumLess> poles_;     // a -> c_{a,1}, c_{a,2}, ... (no trailing zeros)
};

// Coefficient arithmetic used by PF (numbers fast; parameters through together()).
Expr pf_add(const Expr& a, const Expr& b);
Expr pf_mul(const Expr& a, const Expr& b);

}  // namespace wolfsymb
