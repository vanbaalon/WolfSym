// Certified values of the hypergeometric heads (HG-01) by Arb's acb_hypgeom: principal branches as
// Mathematica (2F1: cut (1, inf); U: cut (-inf, 0]), the exact-integer-difference flags of acb_hypgeom_2f1,
// terminating series summed exactly as polynomials, ParameterPole at a genuine lower-parameter pole of the
// ordinary function. Precision escalation is the caller's (numeric/eval.cpp).
#include <flint/acb_hypgeom.h>

#include <string>

#include "core/error.hpp"
#include "expr/ops.hpp"
#include "hypergeom/heads.hpp"

namespace wolfsymb::hypergeom {

namespace {

bool nonpositive_integer(const Expr& e, long& m) {
    if (!is_integer_number(e) || !num_of(e).fits_si() || num_of(e).get_si() > 0) return false;
    m = -num_of(e).get_si();
    return true;
}

bool integer_difference(const Expr& d) { return is_integer_number(d); }

struct Vec {
    acb_ptr v = nullptr;
    slong n = 0;
    explicit Vec(slong len) : v(_acb_vec_init(len > 0 ? len : 1)), n(len > 0 ? len : 1) {}
    ~Vec() { _acb_vec_clear(v, n); }
    Vec(const Vec&) = delete;
};

struct Tmp {
    acb_t v;
    Tmp() { acb_init(v); }
    ~Tmp() { acb_clear(v); }
    Tmp(const Tmp&) = delete;
};

constexpr long kDirectMax = 20000;  // terminating series up to this degree are summed term by term

// sum_{k=0}^{n} prod (a)_k / prod (b)_k z^k / k!  (regularized: 1/Gamma(b + k) for each lower parameter, 0 at
// its poles). For the ordinary function, (b)_k is nonzero for k <= n (checked by the caller).
void terminating_sum(acb_t res, const std::vector<const acb_struct*>& a, const std::vector<const acb_struct*>& b,
                     const std::vector<long>& pole, const acb_struct* z, long n, bool reg, slong prec) {
    Tmp t, s, u, w;
    acb_one(t.v);
    acb_zero(s.v);
    size_t q = b.size();
    Vec r((slong)q);  // regularized: 1/Gamma(b_j + k)
    if (reg)
        for (size_t j = 0; j < q; ++j) {
            if (pole[j] >= 0) acb_zero(r.v + j);
            else acb_rgamma(r.v + j, b[j], prec);
        }
    for (long k = 0; k <= n; ++k) {
        acb_set(u.v, t.v);
        if (reg)
            for (size_t j = 0; j < q; ++j) acb_mul(u.v, u.v, r.v + j, prec);
        acb_add(s.v, s.v, u.v, prec);
        if (k == n) break;
        for (const acb_struct* x : a) {
            acb_add_si(w.v, x, k, prec);
            acb_mul(t.v, t.v, w.v, prec);
        }
        acb_mul(t.v, t.v, z, prec);
        acb_div_si(t.v, t.v, k + 1, prec);
        for (size_t j = 0; j < q; ++j) {
            if (reg) {
                if (pole[j] >= 0 && k + 1 <= pole[j]) continue;      // 1/Gamma(nonpositive integer) = 0
                if (pole[j] >= 0 && k + 1 == pole[j] + 1) { acb_one(r.v + j); continue; }  // 1/Gamma(1)
                acb_add_si(w.v, b[j], k, prec);
                acb_div(r.v + j, r.v + j, w.v, prec);
            } else {
                acb_add_si(w.v, b[j], k, prec);
                acb_div(t.v, t.v, w.v, prec);
            }
        }
    }
    acb_swap(res, s.v);
}

// Gauss's sum 2F1(a, b; c; 1) = Gamma(c) Gamma(c - a - b) / (Gamma(c - a) Gamma(c - b)) for Re(c - a - b) > 0;
// for Re(c - a - b) <= 0 the series diverges (Mathematica: ComplexInfinity): an indeterminate ball.
void gauss_sum(acb_t res, const acb_struct* a, const acb_struct* b, const acb_struct* c, bool reg, slong prec) {
    Tmp s, g, t;
    acb_sub(s.v, c, a, prec);
    acb_sub(s.v, s.v, b, prec);
    if (!arb_is_positive(acb_realref(s.v))) {
        acb_indeterminate(res);
        return;
    }
    acb_gamma(g.v, s.v, prec);
    acb_sub(t.v, c, a, prec);
    acb_rgamma(t.v, t.v, prec);
    acb_mul(g.v, g.v, t.v, prec);
    acb_sub(t.v, c, b, prec);
    acb_rgamma(t.v, t.v, prec);
    acb_mul(g.v, g.v, t.v, prec);
    if (!reg) {
        acb_gamma(t.v, c, prec);
        acb_mul(g.v, g.v, t.v, prec);
    }
    acb_swap(res, g.v);
}

}  // namespace

void evaluate(acb_t res, const CallNode& c, const std::function<const acb_struct*(const Expr&)>& at, slong prec) {
    auto hc = describe(c);
    if (!hc) throw UnsupportedDomainError("evaluate: not a hypergeometric call");
    const HyperCall& h = *hc;
    const std::string& name = c.head->name;
    const acb_struct* z = at(h.z);
    if (h.tricomi) {
        const acb_struct* a = at(h.upper[0]);
        const acb_struct* b = at(h.lower[0]);
        if (is_zero(h.z)) {  // U(a, b, 0) = Gamma(1 - b)/Gamma(a - b + 1) for Re(b) < 1, else infinite
            Tmp t, u;
            acb_sub_ui(t.v, b, 1, prec);
            acb_neg(t.v, t.v);  // 1 - b
            if (!arb_is_positive(acb_realref(t.v))) {
                acb_indeterminate(res);
                return;
            }
            acb_gamma(u.v, t.v, prec);
            acb_add(t.v, a, t.v, prec);  // a - b + 1
            acb_rgamma(t.v, t.v, prec);
            acb_mul(res, u.v, t.v, prec);
            return;
        }
        acb_hypgeom_u(res, a, b, z, prec);
        return;
    }
    // Termination and lower-parameter poles, decided on the exact parameters.
    long n_term = -1;
    for (const Expr& a : h.upper) {
        long m;
        if (nonpositive_integer(a, m) && (n_term < 0 || m < n_term)) n_term = m;
    }
    std::vector<long> pole(h.lower.size(), -1);
    for (size_t j = 0; j < h.lower.size(); ++j) {
        long m;
        if (!nonpositive_integer(h.lower[j], m)) continue;
        pole[j] = m;
        if (!h.regularized && !(n_term >= 0 && n_term <= m))
            throw ParameterPole(name + ": the lower parameter " + std::to_string(-m) +
                                " is a pole of the ordinary function (the series reaches a zero denominator before "
                                "it terminates); " + name + "Regularized is finite there");
    }
    std::vector<const acb_struct*> a, b;
    for (const Expr& x : h.upper) a.push_back(at(x));
    for (const Expr& x : h.lower) b.push_back(at(x));
    if (n_term >= 0 && n_term <= kDirectMax) {
        terminating_sum(res, a, b, pole, z, n_term, h.regularized, prec);
        return;
    }
    size_t p = a.size(), q = b.size();
    if (p == 0 && q == 1) {
        acb_hypgeom_0f1(res, b[0], z, h.regularized, prec);
        return;
    }
    if (p == 1 && q == 1) {
        acb_hypgeom_1f1(res, a[0], b[0], z, h.regularized, prec);
        return;
    }
    if (p == 2 && q == 1) {
        if (is_one(h.z)) {
            gauss_sum(res, a[0], a[1], b[0], h.regularized, prec);
            return;
        }
        int flags = h.regularized ? ACB_HYPGEOM_2F1_REGULARIZED : 0;
        const Expr &ea = h.upper[0], &eb = h.upper[1], &ec = h.lower[0];
        if (integer_difference(sub(ea, eb))) flags |= ACB_HYPGEOM_2F1_AB;
        if (integer_difference(sub(ea, ec))) flags |= ACB_HYPGEOM_2F1_AC;
        if (integer_difference(sub(eb, ec))) flags |= ACB_HYPGEOM_2F1_BC;
        if (integer_difference(sub(add(ea, eb), ec))) flags |= ACB_HYPGEOM_2F1_ABC;
        acb_hypgeom_2f1(res, a[0], a[1], b[0], z, flags, prec);
        return;
    }
    if (p == 1 && q == 0) {  // 1F0 (= its regularized form)(a; ; z) = (1 - z)^(-a), principal (continuous from below on z > 1)
        Tmp t, e;
        acb_sub_ui(t.v, z, 1, prec);
        acb_neg(t.v, t.v);
        acb_neg(e.v, a[0]);
        acb_pow(res, t.v, e.v, prec);
        return;
    }
    if (p > q + 1)
        throw NoCertifiedMethod(name + ": p > q + 1 and the series does not terminate; a divergent series has no value "
                                "without a stated summation (use wolfsymb.hypergeom.hyper_divergent with summation=\"mb\" or \"borel\")");
    if (p == q + 1) {
        Tmp m, one;
        acb_abs(acb_realref(m.v), z, prec);
        acb_one(one.v);
        if (!arb_lt(acb_realref(m.v), acb_realref(one.v)))
            throw NoCertifiedMethod(name + ": |z| >= 1 for a q+1Fq series needs analytic continuation: "
                                    "use hyper_eval (the planner continues it: transport, expansion at infinity, unit argument)");
    }
    // Regularized with lower poles: the series starts at k = K = max m_j + 1,
    //   pFq~ = z^K prod (a)_K / (K! prod Gamma(b + K)) (p+1)F(q+1)(a + K, 1; b + K, K + 1; z).
    long K = -1;
    for (long m : pole) K = m + 1 > K ? m + 1 : K;
    if (h.regularized && K > 0) {
        Vec av((slong)p + 1), bv((slong)q + 1);
        Tmp pre, t;
        acb_pow_ui(pre.v, z, (ulong)K, prec);
        for (size_t i = 0; i < p; ++i) {
            acb_rising_ui(t.v, a[i], (ulong)K, prec);
            acb_mul(pre.v, pre.v, t.v, prec);
            acb_add_si(av.v + i, a[i], K, prec);
        }
        acb_one(av.v + p);
        for (size_t j = 0; j < q; ++j) {
            acb_add_si(bv.v + j, b[j], K, prec);
            acb_rgamma(t.v, bv.v + j, prec);
            acb_mul(pre.v, pre.v, t.v, prec);
        }
        acb_set_si(bv.v + q, K + 1);
        acb_set_si(t.v, K + 1);
        acb_rgamma(t.v, t.v, prec);  // 1/K!
        acb_mul(pre.v, pre.v, t.v, prec);
        acb_hypgeom_pfq(t.v, av.v, (slong)p + 1, bv.v, (slong)q + 1, z, 0, prec);
        acb_mul(res, pre.v, t.v, prec);
        return;
    }
    Vec av((slong)p), bv((slong)q);
    for (size_t i = 0; i < p; ++i) acb_set(av.v + i, a[i]);
    for (size_t j = 0; j < q; ++j) acb_set(bv.v + j, b[j]);
    acb_hypgeom_pfq(res, av.v, (slong)p, bv.v, (slong)q, z, h.regularized, prec);
}

}  // namespace wolfsymb::hypergeom
