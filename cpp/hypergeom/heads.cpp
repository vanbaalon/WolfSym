// Symbolic rules of the hypergeometric heads (HG-01): descriptions, L0, d/dz, Taylor coefficients, and
// the reserved variadic hypergeometricPFQ registered with the expression core (expr/traits.hpp).
#include "hypergeom/heads.hpp"

#include "hypergeom/derivative.hpp"

#include <string>

#include "core/error.hpp"
#include "expr/ops.hpp"
#include "expr/traits.hpp"

namespace wolfsymb::hypergeom {

namespace {

bool nonpositive_integer(const Expr& e, long& m) {  // e = -m, m >= 0
    if (!is_integer_number(e) || !num_of(e).fits_si() || num_of(e).get_si() > 0) return false;
    m = -num_of(e).get_si();
    return true;
}

// 1/prod Gamma(b_j): the value of a regularized function at z = 0 (0 at a pole of some Gamma(b_j)).
Expr inverse_gamma_product(Context* ctx, const std::vector<Expr>& lower) {
    std::vector<Expr> f;
    for (const Expr& b : lower) {
        long m;
        if (nonpositive_integer(b, m)) return ctx->zero();
        f.push_back(pow(call(ctx->builtin(Builtin::Gamma), {b}, ctx), ctx->minus_one()));
    }
    return mul(ctx, f);
}

// p and q of a variadic call (validated): the arguments are p, q, a1..ap, b1..bq, z.
void pfq_shape(const std::string& name, const std::vector<Expr>& args, long& p, long& q) {
    auto count = [&](const Expr& e, const char* what) {
        if (!is_integer_number(e) || !num_of(e).fits_si() || num_of(e).get_si() < 0 || num_of(e).get_si() > 1000)
            throw ArityError("'" + name + "': " + what + " must be a non-negative integer (layout p, q, a1..ap, b1..bq, z)");
        return num_of(e).get_si();
    };
    if (args.size() < 3) throw ArityError("'" + name + "' needs p, q, a1..ap, b1..bq, z");
    p = count(args[0], "p");
    q = count(args[1], "q");
    if ((long)args.size() != p + q + 3)
        throw ArityError("'" + name + "' with p = " + std::to_string(p) + ", q = " + std::to_string(q) + " takes " +
                         std::to_string(p + q + 3) + " arguments (p, q, a1..ap, b1..bq, z), got " +
                         std::to_string(args.size()));
}

// The common L0: z = 0 and a zero upper parameter (the series is its first term).
Expr common_l0(Context* ctx, const HyperCall& h) {
    bool trivial = is_zero(h.z);
    for (const Expr& a : h.upper) trivial = trivial || is_zero(a);
    if (!trivial) return Expr();
    return h.regularized ? inverse_gamma_product(ctx, h.lower) : ctx->one();
}

Expr pfq_l0(Context* ctx, const Head* head, const std::vector<Expr>& args) {
    long p, q;
    pfq_shape(head->name, args, p, q);
    bool reg = head->special == Special::PFQRegularized;
    std::vector<Expr> up(args.begin() + 2, args.begin() + 2 + p), lo(args.begin() + 2 + p, args.end() - 1);
    if (q == 1 && p <= 2) return make_pfq(ctx, up, lo, args.back(), reg);  // the fixed heads
    HyperCall h{up, lo, args.back(), reg, false};
    return common_l0(ctx, h);
}

Expr pfq_partial(const CallNode& c, size_t k, Context* ctx) {
    // parameters: hypergeometricPFQDerivative nodes (HG4, hypergeom/derivative.cpp)
    if (k + 1 != c.args.size()) return pfq_parameter_partial(c, k, ctx);
    return z_derivative(c, ctx);
}

}  // namespace

bool is_hyper_head(const Head* h) {
    if (h->is_derivative()) return false;
    if (h->special == Special::PFQ || h->special == Special::PFQRegularized) return true;
    switch (h->builtin) {
        case Builtin::Hypergeometric0F1: case Builtin::Hypergeometric0F1Regularized: case Builtin::Hypergeometric1F1:
        case Builtin::Hypergeometric1F1Regularized: case Builtin::HypergeometricU: case Builtin::Hypergeometric2F1:
        case Builtin::Hypergeometric2F1Regularized:
            return true;
        default: return false;
    }
}

std::optional<HyperCall> describe(const CallNode& c) {
    const Head* h = c.head;
    if (!is_hyper_head(h)) return std::nullopt;
    const auto& a = c.args;
    HyperCall r;
    r.z = a.back();
    if (h->special == Special::PFQ || h->special == Special::PFQRegularized) {
        long p, q;
        pfq_shape(h->name, a, p, q);
        r.upper.assign(a.begin() + 2, a.begin() + 2 + p);
        r.lower.assign(a.begin() + 2 + p, a.end() - 1);
        r.regularized = h->special == Special::PFQRegularized;
        return r;
    }
    switch (h->builtin) {
        case Builtin::Hypergeometric0F1Regularized: r.regularized = true; [[fallthrough]];
        case Builtin::Hypergeometric0F1: r.lower = {a[0]}; break;
        case Builtin::Hypergeometric1F1Regularized: r.regularized = true; [[fallthrough]];
        case Builtin::Hypergeometric1F1: r.upper = {a[0]}; r.lower = {a[1]}; break;
        case Builtin::HypergeometricU: r.upper = {a[0]}; r.lower = {a[1]}; r.tricomi = true; break;
        case Builtin::Hypergeometric2F1Regularized: r.regularized = true; [[fallthrough]];
        default: r.upper = {a[0], a[1]}; r.lower = {a[2]}; break;
    }
    return r;
}

std::optional<HyperCall> describe(const Expr& e) {
    if (e.kind() != Kind::Call) return std::nullopt;
    return describe(as<CallNode>(e));
}

Expr make_pfq(Context* ctx, const std::vector<Expr>& upper, const std::vector<Expr>& lower, const Expr& z,
              bool regularized) {
    size_t p = upper.size(), q = lower.size();
    if (q == 1 && p <= 2) {
        Builtin b = p == 0 ? (regularized ? Builtin::Hypergeometric0F1Regularized : Builtin::Hypergeometric0F1)
                  : p == 1 ? (regularized ? Builtin::Hypergeometric1F1Regularized : Builtin::Hypergeometric1F1)
                           : (regularized ? Builtin::Hypergeometric2F1Regularized : Builtin::Hypergeometric2F1);
        std::vector<Expr> args(upper);
        args.insert(args.end(), lower.begin(), lower.end());
        args.push_back(z);
        return call(ctx->builtin(b), args, ctx);
    }
    std::vector<Expr> args{integer(ctx, (long)p), integer(ctx, (long)q)};
    args.insert(args.end(), upper.begin(), upper.end());
    args.insert(args.end(), lower.begin(), lower.end());
    args.push_back(z);
    return call(ctx->function(regularized ? "hypergeometricPFQRegularized" : "hypergeometricPFQ", -1), args, ctx);
}

Expr fixed_l0(Context* ctx, const Head* head, const std::vector<Expr>& args) {
    CallNode tmp(head, args);  // a description only (never interned)
    auto h = describe(tmp);
    if (!h) return Expr();
    if (h->tricomi) return is_zero(args[0]) ? ctx->one() : Expr();  // U(0, b, z) = 1
    return common_l0(ctx, *h);
}

Expr z_derivative(const CallNode& c, Context* ctx) {
    auto h = describe(c);
    if (!h) throw UnsupportedDomainError("diff: not a hypergeometric call");
    Expr one = ctx->one();
    std::vector<Expr> up, lo;
    for (const Expr& a : h->upper) up.push_back(add(a, one));
    for (const Expr& b : h->lower) lo.push_back(add(b, one));
    if (h->tricomi)  // U'(a, b, z) = -a U(a + 1, b + 1, z)
        return mul(neg(h->upper[0]), call(c.head, {up[0], lo[0], h->z}, ctx));
    // d/dz pFq = prod a / prod b pFq(a + 1; b + 1; z); regularized: prod a pFq~(a + 1; b + 1; z)
    std::vector<Expr> f(h->upper);
    if (!h->regularized)
        for (const Expr& b : h->lower) f.push_back(pow(b, ctx->minus_one()));
    f.push_back(make_pfq(ctx, up, lo, h->z, h->regularized));
    return mul(ctx, f);
}

Expr taylor_coefficient(Context* ctx, const HyperCall& h, long k) {
    if (h.tricomi) throw UnsupportedDomainError("series: hypergeometricU has a branch point at z = 0");
    // Terms vanish from the first zero upper factor on (a terminating series).
    long n_term = -1;
    for (const Expr& a : h.upper) {
        long m;
        if (nonpositive_integer(a, m) && (n_term < 0 || m < n_term)) n_term = m;
    }
    if (n_term >= 0 && k > n_term) return ctx->zero();
    std::vector<Expr> f;
    Expr one = ctx->one();
    for (long j = 0; j < k; ++j) {
        Expr jj = integer(ctx, j);
        for (const Expr& a : h.upper) f.push_back(add(a, jj));
        if (!h.regularized)
            for (const Expr& b : h.lower) {
                Expr d = add(b, jj);
                if (is_zero(d))
                    throw ParameterPole("series: the ordinary hypergeometric function has a pole at the lower "
                                        "parameter " + std::to_string(-j) + "; use the regularized form");
                f.push_back(pow(d, ctx->minus_one()));
            }
    }
    Num kf(1);
    for (long j = 2; j <= k; ++j) kf = kf * Num(j);
    f.push_back(number(ctx, Num(1) / kf));
    if (h.regularized)  // 1/Gamma(b + k): 0 at the poles
        for (const Expr& b : h.lower) {
            Expr bk = add(b, integer(ctx, k));
            long m;
            if (nonpositive_integer(bk, m)) return ctx->zero();
            f.push_back(pow(call(ctx->builtin(Builtin::Gamma), {bk}, ctx), ctx->minus_one()));
        }
    return mul(ctx, f);
}

int cut_kind(const HyperCall& h) {
    if (h.tricomi) return 2;
    long m;
    for (const Expr& a : h.upper)
        if (nonpositive_integer(a, m)) return 0;  // a polynomial
    if (h.upper.size() <= h.lower.size()) return 0;
    if (h.upper.size() == h.lower.size() + 1) return 1;
    return 3;
}

}  // namespace wolfsymb::hypergeom

namespace wolfsymb {

void register_hypergeom_head_traits() {
    register_head_traits(Special::PFQ, HeadTraits{hypergeom::pfq_l0, hypergeom::pfq_partial});
    register_head_traits(Special::PFQRegularized, HeadTraits{hypergeom::pfq_l0, hypergeom::pfq_partial});
    hypergeom::register_pfq_derivative_traits();  // HG4: hypergeometricPFQDerivative
}

}  // namespace wolfsymb
