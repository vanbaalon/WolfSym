// Internal helpers shared by the polynomial kernels (not a public header).
#pragma once

#include <algorithm>
#include <string>
#include <vector>

#include <flint/fmpq_mpoly.h>

#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "poly/poly.hpp"

namespace wolfsymb::poly_detail {

// RAII wrapper for fmpq_mpoly.

class MP {
public:
    explicit MP(const fmpq_mpoly_ctx_struct* c) : c_(c) { fmpq_mpoly_init(p_, c_); }
    MP(const MP& o) : c_(o.c_) { fmpq_mpoly_init(p_, c_); fmpq_mpoly_set(p_, o.p_, c_); }
    MP(MP&& o) noexcept : c_(o.c_) { fmpq_mpoly_init(p_, c_); fmpq_mpoly_swap(p_, o.p_, c_); }
    MP& operator=(const MP& o) { if (this != &o) fmpq_mpoly_set(p_, o.p_, c_); return *this; }
    MP& operator=(MP&& o) noexcept { fmpq_mpoly_swap(p_, o.p_, c_); return *this; }
    ~MP() { fmpq_mpoly_clear(p_, c_); }

    fmpq_mpoly_struct* get() { return p_; }
    const fmpq_mpoly_struct* get() const { return p_; }
    const fmpq_mpoly_ctx_struct* ctx() const { return c_; }
    slong length() const { return fmpq_mpoly_length(p_, c_); }
    bool is_zero() const { return fmpq_mpoly_is_zero(p_, c_); }
    bool is_one() const { return fmpq_mpoly_is_one(p_, c_); }

    MP operator+(const MP& o) const { MP r(c_); fmpq_mpoly_add(r.p_, p_, o.p_, c_); return r; }
    MP operator-(const MP& o) const { MP r(c_); fmpq_mpoly_sub(r.p_, p_, o.p_, c_); return r; }
    MP operator*(const MP& o) const { MP r(c_); fmpq_mpoly_mul(r.p_, p_, o.p_, c_); return r; }
    MP neg() const { MP r(c_); fmpq_mpoly_neg(r.p_, p_, c_); return r; }
    MP pow(ulong k) const {
        MP r(c_);
        if (!fmpq_mpoly_pow_ui(r.p_, p_, k, c_)) throw ExpansionBudgetExceeded("polynomial power too large");
        return r;
    }
    MP exact_div(const MP& o) const {
        MP r(c_);
        if (!fmpq_mpoly_divides(r.p_, p_, o.p_, c_))
            throw Error("InternalError", "E_INTERNAL", "inexact polynomial division");
        return r;
    }

private:
    fmpq_mpoly_t p_;
    const fmpq_mpoly_ctx_struct* c_;
};

// ---------------------------------------------------------------- generators

enum class Mode { Laurent, Rational };

inline void collect_gens(const Expr& root, Mode mode, ExprSet& gens) {
    ExprSet seen;
    std::vector<Expr> stack{root};
    while (!stack.empty()) {
        Expr n = stack.back();
        stack.pop_back();
        if (!seen.insert(n).second) continue;
        switch (n.kind()) {
            case Kind::Number:
                break;
            case Kind::Add:
                for (auto& t : as<AddNode>(n).terms) stack.push_back(t);
                break;
            case Kind::Mul:
                for (auto& f : as<MulNode>(n).factors) stack.push_back(f);
                break;
            case Kind::Pow: {
                auto& p = as<PowNode>(n);
                if (!is_integer_number(p.exp) || is_number(p.base)) {
                    gens.insert(n);  // radicals, symbolic and fractional powers are atoms
                } else if (mode == Mode::Laurent && p.base.kind() == Kind::Add &&
                           num_of(p.exp).is_negative_real()) {
                    gens.insert(pow(p.base, n.ctx()->minus_one()));  // 1/(sum) is an atom
                } else {
                    stack.push_back(p.base);
                }
                break;
            }
            default:  // symbols, constants, calls
                gens.insert(n);
        }
    }
}

inline double binomial_estimate(double n, double k) {
    // C(n + k - 1, k), the number of monomials of degree k in n terms (upper bound).
    double r = 1;
    for (double i = 1; i <= k; ++i) {
        r = r * (n + i - 1) / i;
        if (r > 1e18) return 1e18;
    }
    return r;
}

inline void check_terms(double estimate, const Budget& b) {
    if (b.max_terms >= 0 && estimate > (double)b.max_terms)
        throw ExpansionBudgetExceeded("expansion would produce up to " + std::to_string((long long)estimate) +
                                      " terms, above the budget of " + std::to_string(b.max_terms));
}

inline void check_exponents_fit(const Expr& e) {
    for (const Expr& n : postorder(e))
        if (n.kind() == Kind::Pow && is_integer_number(as<PowNode>(n).exp) && !num_of(as<PowNode>(n).exp).fits_si())
            throw ExpansionBudgetExceeded("integer exponent too large to expand");
}


}  // namespace wolfsymb::poly_detail
