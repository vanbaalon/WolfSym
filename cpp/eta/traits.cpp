// Rules of the reserved heads eta(u, s1, ..., sk) and mzv(s1, ..., sk) for the expression
// core (expr/traits.hpp): L0 values and derivatives (ETA-1 §1; indices are integers, a
// negative index is a twisted letter).
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "expr/traits.hpp"

namespace wolfsymb {

namespace {

// (all indices small nonzero integers, weight sum |s_j|, twist prod sign(s_j)) from args[first..].
bool word_of(const std::vector<Expr>& args, size_t first, long& weight, long& twist) {
    weight = 0;
    twist = 1;
    for (size_t i = first; i < args.size(); ++i) {
        const Expr& s = args[i];
        if (!is_integer_number(s) || !num_of(s).fits_si() || num_of(s).get_si() == 0) return false;
        long v = num_of(s).get_si();
        weight += v < 0 ? -v : v;
        if (v < 0) twist = -twist;
    }
    return true;
}

// eta(u) = 1; eta(I, s...) = Z_s I^(-|s|) zeta(s...) for convergent words (a word starting with
// 1 diverges: its regularised value is not a zeta value).
Expr eta_l0(Context* ctx, const Head*, const std::vector<Expr>& args) {
    if (args.size() == 1) return ctx->one();
    long weight, twist;
    bool indices = word_of(args, 1, weight, twist);
    if (indices && !is_one(args[1]) && is_number(args[0]) && num_of(args[0]) == Num::imaginary_unit()) {
        std::vector<Expr> w(args.begin() + 1, args.end());
        bool riemann = w.size() == 1 && num_of(w[0]).is_positive_real();
        Expr z = riemann ? call(ctx->builtin(Builtin::Zeta), w, ctx) : call(ctx->function("mzv", -1), w, ctx);
        return mul(integer(ctx, twist), mul(pow_si(imaginary_unit(ctx), -weight), z));
    }
    return Expr();
}

// mzv(s) with one positive index is zeta(s) (zeta(-s) with one index is alternating: kept).
Expr mzv_l0(Context* ctx, const Head*, const std::vector<Expr>& args) {
    if (args.size() == 1 && !(is_number(args[0]) && num_of(args[0]).is_negative_real()))
        return call(ctx->builtin(Builtin::Zeta), args, ctx);
    return Expr();
}

// d eta_w(u)/du = -sum_j s_j eta_{w + e_j}(u); the indices are constants.
Expr eta_partial(const CallNode& c, size_t k, Context* ctx) {
    if (k != 0) throw UnsupportedDomainError("diff: the indices of 'eta' are integer constants");
    std::vector<Expr> parts;
    for (size_t j = 1; j < c.args.size(); ++j) {
        std::vector<Expr> a = c.args;
        bool twisted = is_number(a[j]) && num_of(a[j]).is_negative_real();  // index |s|, twist kept
        a[j] = twisted ? sub(a[j], ctx->one()) : add(a[j], ctx->one());
        parts.push_back(mul(twisted ? c.args[j] : neg(c.args[j]), call(c.head, a, ctx)));
    }
    return add(ctx, parts);
}

Expr mzv_partial(const CallNode&, size_t, Context*) {
    throw UnsupportedDomainError("diff: the indices of 'zeta' are integer constants");
}

}  // namespace

void register_eta_head_traits() {
    register_head_traits(Special::Eta, HeadTraits{eta_l0, eta_partial});
    register_head_traits(Special::MZV, HeadTraits{mzv_l0, mzv_partial});
}

}  // namespace wolfsymb
