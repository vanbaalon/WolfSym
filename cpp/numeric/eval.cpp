#include "core/deadline.hpp"
#include "core/cite.hpp"
#include "numeric/eval.hpp"
#include "physics/special.hpp"

#include <flint/acb.h>
#include <flint/acb_dirichlet.h>
#include <flint/acb_calc.h>
#include <flint/arb_calc.h>
#include <flint/acb_elliptic.h>
#include <flint/acb_hypgeom.h>
#include <flint/acb_modular.h>
#include <flint/acb_poly.h>
#include <flint/arb_fmpz_poly.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/arb.h>

#include <cmath>
#include <deque>
#include <map>

#include "eta/eta.hpp"
#include "expr/ops.hpp"
#include "poly/poly.hpp"
#include "polylog/mpltools.hpp"
#include "polylog/svgpl.hpp"
#include "polylog/ssum.hpp"
#include "polylog/svhpl.hpp"
#include "polylog/polylog.hpp"
#include "polylog/rules.hpp"
#include "hypergeom/heads.hpp"
#include "hypergeom/appell.hpp"
#include "hypergeom/derivative.hpp"
#include "algebraic/algebraic.hpp"

namespace wolfsymb {

namespace {

struct Ball {
    acb_t v;
    Ball() { acb_init(v); }
    Ball(const Ball&) = delete;
    ~Ball() { acb_clear(v); }
};

void set_num(acb_t z, const Num& n, slong prec) {
    arb_set_fmpq(acb_realref(z), n.re(), prec);
    arb_set_fmpq(acb_imagref(z), n.im(), prec);
}

bool is_variadic(const CallNode& c, const char* name) {
    return !c.head->is_derivative() && c.head->arity < 0 && c.head->name == name;
}

// A condition the balls at this precision cannot decide (retried at higher precision).
struct Undecided {};

// The ball [a, b] with midpoint and radius exact whenever they are representable (arb_set_interval_arf
// rounds the radius up by an ulp even when exact, which would put [0, 1] below 0). Overwrites a and b.
void set_interval_exact(arb_t out, arf_t a, arf_t b) {
    arf_add(arb_midref(out), a, b, ARF_PREC_EXACT, ARF_RND_DOWN);
    arf_mul_2exp_si(arb_midref(out), arb_midref(out), -1);
    arf_sub(b, b, a, ARF_PREC_EXACT, ARF_RND_DOWN);
    arf_mul_2exp_si(b, b, -1);
    arf_get_mag_lower(arb_radref(out), b);
    arf_set_mag(a, arb_radref(out));
    if (!arf_equal(a, b)) arf_get_mag(arb_radref(out), b);
}

bool is_logic(const Expr& n) {  // children are evaluated on demand, never eagerly
    if (n.kind() != Kind::Call) return false;
    const Head* h = as<CallNode>(n).head;
    return h->special == Special::Piecewise || h->special == Special::And || h->special == Special::Or ||
           (!h->is_derivative() && h->builtin == Builtin::Not);
}

bool is_predicate(const Expr& n) {
    if (n.kind() != Kind::Call) return false;
    const Head* h = as<CallNode>(n).head;
    if (h->is_derivative()) return false;
    if (h->special == Special::And || h->special == Special::Or) return true;
    switch (h->builtin) {
        case Builtin::Lt: case Builtin::Le: case Builtin::Eq: case Builtin::Ne: case Builtin::Not:
        case Builtin::True: case Builtin::False: return true;
        default: return false;
    }
}

// Jacobi sn, cn, dn from theta functions: tau = i K(1 - m)/K(m), z = u/(2 K(m)) (Arb's theta(z) is the
// classical theta(pi z)); m = 0 and m = 1 directly (circular and hyperbolic).
void jacobi_sn_cn_dn(acb_t sn, acb_t cn, acb_t dn, const acb_t u, const acb_t m, slong prec) {
    if (acb_is_zero(m)) {
        acb_sin_cos(sn, cn, u, prec);
        acb_one(dn);
        return;
    }
    if (acb_is_one(m)) {
        acb_tanh(sn, u, prec);
        acb_sech(cn, u, prec);
        acb_set(dn, cn);
        return;
    }
    acb_t k, kp, tau, z, t1, t2, t3, t4, z1, z2, z3, z4;
    for (acb_struct* p : {k, kp, tau, z, t1, t2, t3, t4, z1, z2, z3, z4}) acb_init(p);
    acb_elliptic_k(k, m, prec);
    acb_sub_ui(kp, m, 1, prec);
    acb_neg(kp, kp);
    acb_elliptic_k(kp, kp, prec);
    acb_div(tau, kp, k, prec);
    acb_mul_onei(tau, tau);
    acb_mul_2exp_si(z, k, 1);
    acb_div(z, u, z, prec);
    acb_modular_theta(t1, t2, t3, t4, z, tau, prec);
    acb_zero(z);
    acb_modular_theta(z1, z2, z3, z4, z, tau, prec);
    acb_mul(sn, z3, t1, prec);                      // sn = th3(0) th1(z) / (th2(0) th4(z))
    acb_mul(z, z2, t4, prec);
    acb_div(sn, sn, z, prec);
    acb_mul(cn, z4, t2, prec);                      // cn = th4(0) th2(z) / (th2(0) th4(z))
    acb_div(cn, cn, z, prec);
    acb_mul(dn, z4, t3, prec);                      // dn = th4(0) th3(z) / (th3(0) th4(z))
    acb_mul(z, z3, t4, prec);
    acb_div(dn, dn, z, prec);
    for (acb_struct* p : {k, kp, tau, z, t1, t2, t3, t4, z1, z2, z3, z4}) acb_clear(p);
}

// am(u|m) = arg(cn + I sn), continued along real u when K(m) is real: the branch nearest pi u/(2K).
void jacobi_am(acb_t r, const acb_t u, const acb_t m, slong prec) {
    acb_t sn, cn, dn;
    acb_init(sn);
    acb_init(cn);
    acb_init(dn);
    jacobi_sn_cn_dn(sn, cn, dn, u, m, prec);
    acb_mul_onei(sn, sn);
    acb_add(cn, cn, sn, prec);
    acb_log(r, cn, prec);
    acb_div_onei(r, r);
    if (acb_is_real(m) && arf_cmp_si(arb_midref(acb_realref(m)), 1) < 0) {
        acb_elliptic_k(dn, m, prec);                // linear part pi Re(u) / (2K)
        arb_const_pi(acb_imagref(sn), prec);
        arb_mul(acb_realref(sn), acb_realref(u), acb_imagref(sn), prec);
        arb_div(acb_realref(sn), acb_realref(sn), acb_realref(dn), prec);
        arb_mul_2exp_si(acb_realref(sn), acb_realref(sn), -1);
        double d = (arf_get_d(arb_midref(acb_realref(sn)), ARF_RND_NEAR) - arf_get_d(arb_midref(acb_realref(r)), ARF_RND_NEAR)) /
                   (2 * M_PI);
        double turns = std::nearbyint(d);
        if (std::isfinite(turns) && turns != 0) {
            arb_mul_si(acb_imagref(sn), acb_imagref(sn), 2 * (slong)turns, prec);
            arb_add(acb_realref(r), acb_realref(r), acb_imagref(sn), prec);
        }
    }
    acb_clear(sn);
    acb_clear(cn);
    acb_clear(dn);
}

// The lattice of invariants g2, g3 as omega (Z + tau Z): half-periods R_F(0, e_j - e_k, e_j - e_l) from the
// roots e of 4 t^3 - g2 t - g3; a basis is accepted only when Arb's invariants of (1, tau) give back g2, g3.
void weierstrass_lattice(acb_t omega, acb_t tau, const acb_t g2, const acb_t g3, slong prec) {
    acb_poly_t p;
    acb_ptr e = _acb_vec_init(3), w = _acb_vec_init(3);
    acb_t a, b, G2, G3, d;
    for (acb_struct* x : {a, b, G2, G3, d}) acb_init(x);
    acb_poly_init(p);
    acb_poly_set_coeff_si(p, 3, 4);
    acb_neg(a, g2);
    acb_poly_set_coeff_acb(p, 1, a);
    acb_neg(a, g3);
    acb_poly_set_coeff_acb(p, 0, a);
    bool ok = acb_poly_find_roots(e, p, nullptr, 0, prec) == 3;
    bool real_roots = ok && acb_is_real(g2) && acb_is_real(g3);
    for (int j = 0; real_roots && j < 3; ++j) real_roots = arb_contains_zero(acb_imagref(e + j));
    if (real_roots) {
        // Three real roots e1 > e2 > e3 (positive discriminant): the general formula puts R_F's arguments on
        // its branch cut. omega1 = R_F(0, e1 - e2, e1 - e3) and omega3 = i R_F(0, e1 - e3, e2 - e3) instead.
        for (int j = 0; j < 3; ++j) arb_zero(acb_imagref(e + j));
        for (int i = 0; i < 3; ++i)
            for (int j = i + 1; j < 3; ++j)
                if (arf_cmp(arb_midref(acb_realref(e + i)), arb_midref(acb_realref(e + j))) < 0) acb_swap(e + i, e + j);
        acb_zero(d);
        acb_sub(a, e + 0, e + 1, prec);
        acb_sub(b, e + 0, e + 2, prec);
        acb_elliptic_rf(w + 0, d, a, b, 0, prec);
        acb_sub(a, e + 0, e + 2, prec);
        acb_sub(b, e + 1, e + 2, prec);
        acb_elliptic_rf(w + 1, d, a, b, 0, prec);
        acb_mul_onei(w + 1, w + 1);
        acb_add(w + 2, w + 0, w + 1, prec);
        ok = acb_is_finite(w + 0) && acb_is_finite(w + 1);
    }
    for (int j = 0; ok && !real_roots && j < 3; ++j) {
        acb_sub(a, e + j, e + (j + 1) % 3, prec);
        acb_sub(b, e + j, e + (j + 2) % 3, prec);
        acb_zero(d);
        acb_elliptic_rf(w + j, d, a, b, 0, prec);
        ok = acb_is_finite(w + j);
    }
    bool found = false;
    for (int i = 0; ok && !found && i < 3; ++i)
        for (int j = 0; !found && j < 3; ++j) {
            if (i == j) continue;
            acb_div(tau, w + j, w + i, prec);
            if (arb_contains_zero(acb_imagref(tau))) continue;
            if (arb_is_negative(acb_imagref(tau))) acb_neg(tau, tau);
            acb_mul_2exp_si(omega, w + i, 1);
            acb_elliptic_invariants(G2, G3, tau, prec);
            acb_pow_ui(a, omega, 4, prec);           // G2 = g2 omega^4, G3 = g3 omega^6 for the right lattice
            acb_mul(a, a, g2, prec);
            acb_sub(a, a, G2, prec);
            acb_pow_ui(b, omega, 6, prec);
            acb_mul(b, b, g3, prec);
            acb_sub(b, b, G3, prec);
            mag_t t;
            mag_init(t);
            acb_get_mag(t, a);
            double ra = mag_get_d(t);
            acb_get_mag(t, b);
            double rb = mag_get_d(t);
            acb_get_mag(t, G2);
            double s2 = mag_get_d(t);
            acb_get_mag(t, G3);
            double s3 = mag_get_d(t);
            mag_clear(t);
            double tol = std::ldexp(1.0, -(int)std::min<slong>(prec / 2, 500));
            found = ra <= tol * (1 + s2 + s3) && rb <= tol * (1 + s2 + s3);
        }
    _acb_vec_clear(e, 3);
    _acb_vec_clear(w, 3);
    for (acb_struct* x : {a, b, G2, G3, d}) acb_clear(x);
    acb_poly_clear(p);
    if (!found) throw NumericalPrecisionError("evaluate: no period lattice for these invariants (g2^3 = 27 g3^2 is degenerate)");
}

bool is_root_sum_node(const Expr& n) {
    return n.kind() == Kind::Call && as<CallNode>(n).head->builtin == Builtin::RootSum &&
           !as<CallNode>(n).head->is_derivative();
}

// Post-order that does not enter piecewise/and/or/not nodes: their parts are evaluated lazily.
std::vector<Expr> lazy_postorder(const Expr& root) {
    std::vector<Expr> out;
    ExprSet seen;
    std::vector<std::pair<Expr, bool>> stack{{root, false}};
    while (!stack.empty()) {
        auto [n, expanded] = stack.back();
        stack.pop_back();
        if (expanded) { out.push_back(n); continue; }
        if (!seen.insert(n).second) continue;
        stack.push_back({n, true});
        if (is_logic(n)) continue;
        if (is_root_sum_node(n)) continue;  // its form is evaluated at the roots (root_sum)
        std::vector<Expr> kids = children(n);
        for (auto it = kids.rbegin(); it != kids.rend(); ++it) stack.push_back({*it, false});
    }
    return out;
}

class Evaluator {
public:
    // box: inputs are enclosures of whole boxes (GFX-CORE-007); undecided conditions and jumps then give
    // the hull of the possible values instead of Undecided.
    explicit Evaluator(slong prec, bool box = false) : prec_(prec), box_(box) {}
    // analytic: the value must also certify holomorphy on the input balls (Arb's integrator, order 1);
    // a function that may not be holomorphic there gives a non-finite value.
    void set_analytic(bool a) { analytic_ = a; }

    // Truth of a predicate: 1 true, 0 false, -1 not decided at this precision (Kleene logic for
    // and/or/not; ordering needs real values; non-finite values are undecided).
    int truth(const Expr& c) {
        auto it = truth_.find(c);
        if (it != truth_.end()) return it->second;
        int t = truth_step(c);
        truth_.emplace(c, t);
        return t;
    }

    void prepare(const Expr& root) { batch_mzv(postorder(root)); }
    void prepare_all(const std::vector<Expr>& roots) {
        ExprSet seen;
        std::vector<Expr> order;
        for (const Expr& r : roots)
            for (const Expr& n : postorder(r))
                if (seen.insert(n).second) order.push_back(n);
        batch_mzv(order);
    }
    // The symbol takes the value of a closed expression (evaluated here, shared with the outputs).
    void bind(const Expr& symbol, const Expr& value) {
        ensure(value);
        index_[symbol] = index_.at(value);
    }
    void bind_ball(const Expr& symbol, const acb_t v) {
        balls_.emplace_back();
        acb_set(balls_.back().v, v);
        index_[symbol] = balls_.size() - 1;
    }
    const acb_struct* value(const Expr& e) {
        ensure(e);
        return at(e);
    }
    bool certified() const { return certified_; }
    ~Evaluator() {
        if (mzv_vals_) _arb_vec_clear(mzv_vals_, (slong)mzv_index_.size());
    }

    void run(const Expr& root, acb_t out) {
        prepare(root);
        ensure(root);
        acb_set(out, balls_[index_.at(root)].v);
    }

private:
    const acb_struct* at(const Expr& e) { return balls_[index_.at(e)].v; }

    // rootSum(p, form, t) (integrate/rational.hpp): form summed over the roots of p (with multiplicity). Exact
    // rational coefficients: squarefree factors and FLINT's certified complex roots; otherwise the roots of
    // the evaluated polynomial (an indeterminate value when they are not isolated at this precision).
    void root_sum(const CallNode& c, acb_t r) {
        const Expr &p = c.args[0], &form = c.args[1], &t = c.args[2];
        std::vector<std::pair<std::vector<long>, Expr>> cs = coefficients(p, {t});
        long n = -1;
        bool exact = true;
        for (auto& [k, v] : cs) {
            if (k[0] < 0) throw UnsupportedDomainError("rootSum: the first argument must be a polynomial in the bound symbol");
            n = std::max(n, k[0]);
            if (!is_number(v) || !num_of(v).is_real()) exact = false;
        }
        acb_zero(r);
        if (n < 1) return;
        std::vector<std::pair<std::vector<Ball>, long>> groups;  // roots and their multiplicity
        if (exact) {
            fmpq_poly_t q;
            fmpz_poly_t z;
            fmpq_poly_init(q);
            fmpz_poly_init(z);
            for (auto& [k, v] : cs) fmpq_poly_set_coeff_fmpq(q, k[0], num_of(v).re());
            fmpq_poly_get_numerator(z, q);
            fmpz_poly_factor_t f;
            fmpz_poly_factor_init(f);
            fmpz_poly_factor_squarefree(f, z);
            for (slong i = 0; i < f->num; ++i) {
                slong d = fmpz_poly_degree(f->p + i);
                acb_ptr roots = _acb_vec_init(d);
                arb_fmpz_poly_complex_roots(roots, f->p + i, 0, prec_);
                std::vector<Ball> rs(d);
                for (slong j = 0; j < d; ++j) acb_set(rs[j].v, roots + j);
                _acb_vec_clear(roots, d);
                groups.push_back({std::move(rs), (long)f->exp[i]});
            }
            fmpz_poly_factor_clear(f);
            fmpz_poly_clear(z);
            fmpq_poly_clear(q);
        } else {
            acb_poly_t P;
            acb_poly_init(P);
            for (auto& [k, v] : cs) {
                ensure(v);
                acb_poly_set_coeff_acb(P, k[0], at(v));
            }
            acb_ptr roots = _acb_vec_init(n);
            slong found = acb_poly_find_roots(roots, P, nullptr, 0, prec_);
            std::vector<Ball> rs(n);
            for (slong j = 0; j < n; ++j) acb_set(rs[j].v, roots + j);
            _acb_vec_clear(roots, n);
            acb_poly_clear(P);
            if (found < n) {
                acb_indeterminate(r);
                return;
            }
            groups.push_back({std::move(rs), 1});
        }
        std::vector<Expr> others;
        for (const Expr& s : free_symbols(form))
            if (s != t) others.push_back(s);
        for (auto& [rs, mult] : groups)
            for (auto& rho : rs) {
                Evaluator ev(prec_, box_);
                ev.set_analytic(analytic_);
                ev.bind_ball(t, rho.v);
                for (const Expr& s : others) ev.bind_ball(s, value(s));
                ev.prepare(form);
                Ball v;
                acb_set(v.v, ev.value(form));
                if (!ev.certified()) certified_ = false;
                acb_mul_si(v.v, v.v, mult, prec_);
                acb_add(r, r, v.v, prec_);
            }
    }

    // Values of e and of everything it needs (piecewise branches only when chosen).
    void ensure(const Expr& e) {
        if (index_.count(e)) return;
        for (const Expr& n : lazy_postorder(e)) {
            if (index_.count(n)) continue;
            check_deadline();
            Ball tmp;
            step(n, tmp.v);
            balls_.emplace_back();
            acb_swap(balls_.back().v, tmp.v);
            index_.emplace(n, balls_.size() - 1);
        }
    }

    int truth_step(const Expr& c) {
        if (c.kind() != Kind::Call) throw UnsupportedDomainError("evaluate: a condition must be a predicate");
        auto& call = as<CallNode>(c);
        const Head* h = call.head;
        if (h->special == Special::And || h->special == Special::Or) {
            bool is_and = h->special == Special::And;
            bool unknown = false;
            for (const Expr& a : call.args) {
                int t = truth(a);
                if (t == (is_and ? 0 : 1)) return t;   // decided by one part, the rest is not evaluated
                if (t < 0) unknown = true;
            }
            return unknown ? -1 : (is_and ? 1 : 0);
        }
        switch (h->is_derivative() ? Builtin::None : h->builtin) {
            case Builtin::True: return 1;
            case Builtin::False: return 0;
            case Builtin::Not: { int t = truth(call.args[0]); return t < 0 ? -1 : 1 - t; }
            case Builtin::Lt: case Builtin::Le: {
                ensure(call.args[0]);
                ensure(call.args[1]);
                const acb_struct* a = at(call.args[0]);
                const acb_struct* b = at(call.args[1]);
                if (!acb_is_finite(a) || !acb_is_finite(b)) return -1;
                bool ra = arb_is_zero(acb_imagref(a)), rb = arb_is_zero(acb_imagref(b));
                if (!ra || !rb) {
                    if ((!ra && !arb_contains_zero(acb_imagref(a))) || (!rb && !arb_contains_zero(acb_imagref(b))))
                        throw UnsupportedDomainError("evaluate: '" + h->name + "' orders real values; a value is not real");
                    return -1;
                }
                const arb_struct* x = acb_realref(a);
                const arb_struct* y = acb_realref(b);
                if (h->builtin == Builtin::Lt) return arb_lt(x, y) ? 1 : arb_ge(x, y) ? 0 : -1;
                return arb_le(x, y) ? 1 : arb_gt(x, y) ? 0 : -1;
            }
            case Builtin::Eq: case Builtin::Ne: {
                ensure(call.args[0]);
                ensure(call.args[1]);
                const acb_struct* a = at(call.args[0]);
                const acb_struct* b = at(call.args[1]);
                if (!acb_is_finite(a) || !acb_is_finite(b)) return -1;
                int eq = acb_eq(a, b) ? 1 : acb_ne(a, b) ? 0 : -1;
                if (eq < 0) return -1;
                return h->builtin == Builtin::Eq ? eq : 1 - eq;
            }
            default:
                throw UnsupportedDomainError("evaluate: '" + h->name + "' is not a predicate");
        }
    }

    // All multiple zeta values of the expression in one batch (shared suffix sums).
    void batch_mzv(const std::vector<Expr>& order) {
        std::vector<polylog::SignedWord> words;
        for (const Expr& n : order) {
            if (n.kind() != Kind::Call || !is_variadic(as<CallNode>(n), "mzv")) continue;
            std::vector<int> s;
            if (!polylog_indices(as<CallNode>(n).args, 0, s))
                throw UnsupportedDomainError("evaluate: zeta(s1, ..., sk) needs integer indices");
            mzv_index_.emplace(n, words.size());
            words.push_back(s);
        }
        if (words.empty()) return;
        mzv_vals_ = _arb_vec_init((slong)words.size());
        polylog::mzv_batch(mzv_vals_, words, prec_);
    }

    // floor, ceil, truncate, round, fractionalPart of a real interval from its endpoints (arb_floor of a
    // ball is looser); round: half-down at the lower end, half-up at the upper end (encloses ties to even).
    void box_rounding(arb_t r, const arb_t v, Builtin b) {
        arf_t lo, hi, half;
        arf_init(lo);
        arf_init(hi);
        arf_init(half);
        arb_get_lbound_arf(lo, v, prec_);
        arb_get_ubound_arf(hi, v, prec_);
        arf_set_d(half, 0.5);
        Builtin rb = b == Builtin::FractionalPart ? Builtin::Truncate : b;
        auto one = [&](arf_t e, bool upper) {
            switch (rb) {
                case Builtin::Floor: arf_floor(e, e); break;
                case Builtin::Ceil: arf_ceil(e, e); break;
                case Builtin::Truncate: if (arf_sgn(e) < 0) arf_ceil(e, e); else arf_floor(e, e); break;
                default:
                    if (upper) { arf_add(e, e, half, ARF_PREC_EXACT, ARF_RND_DOWN); arf_floor(e, e); }
                    else { arf_sub(e, e, half, ARF_PREC_EXACT, ARF_RND_DOWN); arf_ceil(e, e); }
            }
        };
        one(lo, false);
        one(hi, true);
        set_interval_exact(r, lo, hi);
        if (b == Builtin::FractionalPart) arb_sub(r, v, r, prec_);
        arf_clear(lo);
        arf_clear(hi);
        arf_clear(half);
    }

    void hull_si(acb_t r, long lo, long hi) {  // the real interval [lo, hi]
        arf_t a, b;
        arf_init(a);
        arf_init(b);
        arf_set_si(a, lo);
        arf_set_si(b, hi);
        acb_zero(r);
        set_interval_exact(acb_realref(r), a, b);
        arf_clear(a);
        arf_clear(b);
    }

    // The real scalar helpers take real values: an imaginary part that is not decided to be 0 is
    // undecided while the ball contains 0, an error otherwise.
    const acb_struct* real_arg(const acb_struct* x, const std::string& name) {
        if (arb_is_zero(acb_imagref(x))) return x;
        if (arb_contains_zero(acb_imagref(x))) throw Undecided{};
        throw UnsupportedDomainError("evaluate: '" + name + "' takes real values");
    }

    // Declared functions with a numerical value (core plan W9-6), by name: gamma(z), gamma(a, z) (upper incomplete),
    // factorial, logGamma, productLog/lambertW (one argument, or the branch k first), pochhammer, beta, binomial,
    // the exact algebraic number root(k, c0, ..., cn) (cpp/algebraic, Mathematica's Root order), and Mathematica's
    // reciprocal inverse functions acot(z) = atan(1/z) (acot(0) = pi/2), asec, acsc, acoth, asech, acsch.
    // False when the name is not one of these.
    bool named_value(const CallNode& c, acb_t r) {
        const std::string& f = c.head->name;
        const size_t n = c.args.size();
        if (f == "nielsenPolyLog" || f == "multiPolyLog") {  // through G (polylog/mpltools.hpp)
            std::vector<Expr> a(c.args.begin(), c.args.end());
            evaluate_acb_at(li_to_g(call(c.head, a, c.args[0].ctx())), r, prec_);
            return true;
        }
        auto arg = [&](size_t i) { return at(c.args[i]); };
        if ((f == "gamma" || f == "factorial") && n == 1) {
            if (f == "gamma") {
                acb_gamma(r, arg(0), prec_);
            } else {
                acb_add_ui(r, arg(0), 1, prec_);
                acb_gamma(r, r, prec_);
            }
            return true;
        }
        if (f == "gamma" && n == 2) {
            acb_hypgeom_gamma_upper(r, arg(0), arg(1), 0, prec_);
            return true;
        }
        if (f == "logGamma" && n == 1) {
            acb_lgamma(r, arg(0), prec_);
            return true;
        }
        if ((f == "productLog" || f == "lambertW") && (n == 1 || n == 2)) {
            fmpz_t k;
            fmpz_init(k);
            if (n == 2) {
                if (!is_integer_number(c.args[0])) {
                    fmpz_clear(k);
                    throw UnsupportedDomainError("evaluate: " + f + "(k, z) needs an integer branch k");
                }
                fmpz_set(k, fmpq_numref(num_of(c.args[0]).re()));
            }
            acb_lambertw(r, arg(n - 1), k, 0, prec_);
            fmpz_clear(k);
            return true;
        }
        if (f == "pochhammer" && n == 2) {
            acb_rising(r, arg(0), arg(1), prec_);
            return true;
        }
        if (f == "beta" && n == 2) {   // Gamma(a) Gamma(b) / Gamma(a + b)
            acb_t t;
            acb_init(t);
            acb_add(t, arg(0), arg(1), prec_);
            acb_rgamma(t, t, prec_);
            acb_gamma(r, arg(0), prec_);
            acb_mul(r, r, t, prec_);
            acb_gamma(t, arg(1), prec_);
            acb_mul(r, r, t, prec_);
            acb_clear(t);
            return true;
        }
        if (f == "binomial" && n == 2) {   // Gamma(n + 1) / (Gamma(k + 1) Gamma(n - k + 1)), generic n
            acb_t t;
            acb_init(t);
            acb_add_ui(r, arg(0), 1, prec_);
            acb_gamma(r, r, prec_);
            acb_add_ui(t, arg(1), 1, prec_);
            acb_rgamma(t, t, prec_);
            acb_mul(r, r, t, prec_);
            acb_sub(t, arg(0), arg(1), prec_);
            acb_add_ui(t, t, 1, prec_);
            acb_rgamma(t, t, prec_);
            acb_mul(r, r, t, prec_);
            acb_clear(t);
            return true;
        }
        if (f == "root" && n >= 3) {   // root(k, c0, ..., cn): integer arguments (algebraic.hpp)
            std::vector<std::string> cs;
            for (size_t i = 0; i < n; ++i)
                if (!is_integer_number(c.args[i])) return false;
            for (size_t i = 1; i < n; ++i) cs.push_back(num_of(c.args[i]).to_string());
            long k = num_of(c.args[0]).get_si();
            algebraic::AlgNum v = algebraic::AlgNum::from_root(cs, k);
            qqbar_get_acb(r, v.raw(), prec_);
            return true;
        }
        if (n == 1 && f.size() == 4 && f[0] == 'a' &&
            (f == "acot" || f == "asec" || f == "acsc")) {
            if (acb_is_zero(arg(0))) {
                if (f == "acot") { acb_const_pi(r, prec_); acb_mul_2exp_si(r, r, -1); return true; }
                throw UnsupportedDomainError("evaluate: " + f + "(0) is complex infinity");
            }
            acb_inv(r, arg(0), prec_);
            if (f == "acot") acb_atan(r, r, prec_);
            else if (f == "asec") acb_acos(r, r, prec_);
            else acb_asin(r, r, prec_);
            return true;
        }
        if (n == 1 && (f == "acoth" || f == "asech" || f == "acsch")) {
            if (acb_is_zero(arg(0))) {
                if (f == "acoth") { acb_zero(r); acb_const_pi(r, prec_); acb_mul_2exp_si(r, r, -1); acb_mul_onei(r, r); return true; }
                throw UnsupportedDomainError("evaluate: " + f + "(0) is complex infinity");
            }
            acb_inv(r, arg(0), prec_);
            if (f == "acoth") acb_atanh(r, r, prec_);
            else if (f == "asech") acb_acosh(r, r, prec_);
            else acb_asinh(r, r, prec_);
            return true;
        }
        return false;
    }

    // D_nu(z) (DLMF 12.7.14 and 12.4.1 with 12.2.6-7, U(a, z) = D_(-a-1/2)(z)): for Re z > 0 the Tricomi form
    // 2^(nu/2) e^(-z^2/4) U(-nu/2, 1/2, z^2/2) (no cancellation where D decays); elsewhere the entire Kummer form
    // sqrt(pi) 2^(nu/2) e^(-z^2/4) (M(-nu/2, 1/2, z^2/2)/Gamma((1-nu)/2) - sqrt(2) z M((1-nu)/2, 3/2, z^2/2)/Gamma(-nu/2)).
    void parabolic_cylinder_d(acb_t r, const acb_struct* nu, const acb_struct* z) {
        acb_t w, a, b, t, u, e;
        acb_init(w); acb_init(a); acb_init(b); acb_init(t); acb_init(u); acb_init(e);
        acb_sqr(w, z, prec_);
        acb_mul_2exp_si(w, w, -1);                           // z^2/2
        acb_mul_2exp_si(e, w, -1);
        acb_neg(e, e);
        acb_exp(e, e, prec_);                                // e^(-z^2/4)
        acb_mul_2exp_si(a, nu, -1);
        acb_neg(a, a);                                       // -nu/2
        if (arb_is_positive(acb_realref(z))) {
            acb_one(b);
            acb_mul_2exp_si(b, b, -1);
            acb_hypgeom_u(r, a, b, w, prec_);
        } else {
            acb_one(b);
            acb_mul_2exp_si(b, b, -1);                       // 1/2
            acb_hypgeom_m(t, a, b, w, 0, prec_);
            acb_add(u, a, b, prec_);                         // (1 - nu)/2
            acb_rgamma(r, u, prec_);
            acb_mul(t, t, r, prec_);                         // M(-nu/2, 1/2, w)/Gamma((1-nu)/2)
            acb_set_ui(b, 3);
            acb_mul_2exp_si(b, b, -1);                       // 3/2
            acb_hypgeom_m(r, u, b, w, 0, prec_);
            acb_mul(r, r, z, prec_);
            acb_rgamma(u, a, prec_);
            acb_mul(r, r, u, prec_);
            acb_set_ui(u, 2);
            acb_sqrt(u, u, prec_);
            acb_mul(r, r, u, prec_);                         // sqrt(2) z M((1-nu)/2, 3/2, w)/Gamma(-nu/2)
            acb_sub(r, t, r, prec_);
            acb_const_pi(u, prec_);
            acb_sqrt(u, u, prec_);
            acb_mul(r, r, u, prec_);
        }
        acb_mul(r, r, e, prec_);
        acb_set_ui(u, 2);
        acb_mul_2exp_si(t, nu, -1);
        acb_pow(u, u, t, prec_);                             // 2^(nu/2)
        acb_mul(r, r, u, prec_);
        acb_clear(w); acb_clear(a); acb_clear(b); acb_clear(t); acb_clear(u); acb_clear(e);
    }

    // z touches the real interval [lo, hi] (lo, hi may be infinite): a branch cut along the real axis.
    static bool touches_real(const acb_struct* z, double lo, double hi) {
        if (!arb_contains_zero(acb_imagref(z))) return false;
        arb_t b;
        arb_init(b);
        bool outside = false;
        if (std::isfinite(hi)) { arb_set_d(b, hi); outside = arb_gt(acb_realref(z), b); }
        if (!outside && std::isfinite(lo)) { arb_set_d(b, lo); outside = arb_lt(acb_realref(z), b); }
        arb_clear(b);
        return !outside;
    }

    // Legendre heads: the type (1 default, 2 Ferrers, 3 Hobson) of a call with 2, 3 or 4 arguments.
    static long legendre_type(const CallNode& c) {
        if (c.args.size() == 4 && is_integer_number(c.args[2])) return num_of(c.args[2]).get_si();
        return 1;
    }
    static bool real_in_unit(const acb_struct* z) {      // z real with -1 < z < 1
        if (!arb_is_zero(acb_imagref(z))) return false;
        arb_t t;
        arb_init(t);
        arb_abs(t, acb_realref(z));
        arb_sub_ui(t, t, 1, 64);
        bool r = arb_is_negative(t);
        arb_clear(t);
        return r;
    }
    void acb_hypgeom_legendre_p_or_q(bool isP, acb_t r, const acb_struct* n, const acb_struct* m, const acb_struct* z,
                                     int type) {
        if (isP) acb_hypgeom_legendre_p(r, n, m, z, type, prec_);
        else acb_hypgeom_legendre_q(r, n, m, z, type, prec_);
    }

    // Functions real on real arguments (Jacobi, Weierstrass): drop an imaginary part that only encloses 0.
    void real_for_real(acb_t r, const CallNode& c) {
        for (const Expr& v : c.args)
            if (!arb_is_zero(acb_imagref(at(v)))) return;
        if (arb_contains_zero(acb_imagref(r))) arb_zero(acb_imagref(r));
    }

    // A real ball (exactly) above or below v.
    static bool real_where(const acb_struct* z, long v, bool above) {
        if (!arb_is_zero(acb_imagref(z))) return false;
        arb_t t;
        arb_init(t);
        arb_sub_si(t, acb_realref(z), v, 64);
        bool r = above ? arb_is_positive(t) : arb_is_negative(t);
        arb_clear(t);
        return r;
    }
    static bool nonnegative(const acb_struct* z) { return arb_is_zero(acb_imagref(z)) && arb_is_nonnegative(acb_realref(z)); }

    // Incomplete integrals with amplitude phi and parameter m: 1 - m sin^2 phi on (-inf, 0], or (for complex
    // phi) Re phi at pi/2 + k pi, where the reduction of the amplitude may jump.
    bool amplitude_cut(const acb_struct* phi, const acb_struct* m) {
        acb_t t;
        arb_t u;
        acb_init(t);
        arb_init(u);
        acb_sin(t, phi, prec_);
        acb_sqr(t, t, prec_);
        acb_mul(t, t, m, prec_);
        acb_neg(t, t);
        acb_add_ui(t, t, 1, prec_);
        bool hit = touches_real(t, -INFINITY, 0);
        if (!hit && !arb_is_zero(acb_imagref(phi))) {
            arb_const_pi(u, prec_);
            arb_div(u, acb_realref(phi), u, prec_);
            arb_mul_2exp_si(u, u, 1);                       // 2 Re(phi)/pi: odd integers are the jumps
            arb_sub_ui(u, u, 1, prec_);
            arb_mul_2exp_si(u, u, -1);
            hit = arb_contains_int(u);
        }
        acb_clear(t);
        arb_clear(u);
        return hit;
    }

    // On the current balls, may this call fail to be holomorphic (a cut, a non-holomorphic function)?
    bool maybe_not_holomorphic(const CallNode& c) {
        if (physics::is_special(c.head)) {
            const Head* h = c.head->base ? c.head->base : c.head;
            if (h->builtin == Builtin::BarnesG) return false;
            if (h->builtin == Builtin::EllipticTheta)
                return touches_real(at(c.args[2]), -INFINITY, 0);
            if (h->builtin == Builtin::HurwitzZeta || h->builtin == Builtin::StieltjesGamma2)
                return touches_real(at(c.args[1]), -INFINITY, 0);
            return touches_real(at(c.args[0]), -INFINITY, -1);
        }
        if (c.head->is_derivative()) return false;
        if (c.head->special == Special::Min || c.head->special == Special::Max) return true;
        if (c.head->special == Special::MPL) return true;                   // conservative
        if (c.head->special == Special::SVHPL || c.head->special == Special::SVMPL) return true;  // real analytic only
        if (c.head->special == Special::SSum || c.head->special == Special::SSumEven || c.head->special == Special::SSumOdd ||
            c.head->special == Special::ZSum)
            return touches_real(at(c.args[0]), -INFINITY, -1);
        if (c.head->special == Special::HPL)
            return touches_real(at(c.args[0]), -INFINITY, 0) || touches_real(at(c.args[0]), 1, INFINITY);
        if (hypergeom::is_appell_head(c.head))  // holomorphic inside the series region; conservative outside
            return !hypergeom::appell_in_series_region(c, [this](const Expr& v) { return at(v); });
        if (hypergeom::is_hyper_head(c.head)) {  // cuts in z: (1, inf) for q+1Fq, (-inf, 0] for U
            auto h = hypergeom::describe(c);
            switch (hypergeom::cut_kind(*h)) {
                case 0: return false;
                case 1: return touches_real(at(h->z), 1, INFINITY);
                case 2: return touches_real(at(h->z), -INFINITY, 0);
                default: return true;
            }
        }
        if (c.head->special != Special::None) return false;
        if (c.head->builtin == Builtin::None) {  // the named functions of named_value (W9-6)
            const std::string& f = c.head->name;
            if (f == "logGamma") return touches_real(at(c.args[0]), -INFINITY, 0);
            if (f == "gamma" && c.args.size() == 2) return touches_real(at(c.args[1]), -INFINITY, 0);
            if (f == "productLog" || f == "lambertW")   // principal: cut (-inf, -1/e]; other branches: (-inf, 0]
                return touches_real(at(c.args.back()), -INFINITY,
                                    c.args.size() == 1 || is_zero(c.args[0]) ? -0.36787944117144233 : 0);
            if (f == "acot" || f == "asec" || f == "acsc" || f == "acoth" || f == "asech" || f == "acsch")
                return true;                                                    // conservative
            return false;
        }
        const acb_struct* x = c.args.empty() ? nullptr : at(c.args[0]);
        auto integer_order = [&]() { return is_integer_number(c.args[0]); };
        switch (c.head->builtin) {
            case Builtin::Re: case Builtin::Im: case Builtin::Conjugate: case Builtin::Abs: case Builtin::Arg:
            case Builtin::ATan2: case Builtin::Floor: case Builtin::Ceil: case Builtin::Truncate: case Builtin::Round:
            case Builtin::FractionalPart: case Builtin::Sign: case Builtin::UnitStep:
                return true;
            case Builtin::ASin: case Builtin::ACos: case Builtin::ATanh:
                return touches_real(x, -INFINITY, -1) || touches_real(x, 1, INFINITY);
            case Builtin::ACosh: return touches_real(x, -INFINITY, 1);
            case Builtin::ATan: case Builtin::ASinh: {          // cuts on the imaginary axis, |Im| >= 1
                acb_t t;
                acb_init(t);
                acb_mul_onei(t, x);
                bool hit = touches_real(t, -INFINITY, -1) || touches_real(t, 1, INFINITY);
                acb_clear(t);
                return hit;
            }
            case Builtin::BesselY: case Builtin::BesselK: return touches_real(at(c.args[1]), -INFINITY, 0);
            case Builtin::BesselJ: case Builtin::BesselI:
                return !integer_order() && touches_real(at(c.args[1]), -INFINITY, 0);
            case Builtin::LegendreP: case Builtin::LegendreP3: case Builtin::LegendreP4:
            case Builtin::LegendreQ: case Builtin::LegendreQ3: case Builtin::LegendreQ4: {
                bool isP = c.head->builtin == Builtin::LegendreP || c.head->builtin == Builtin::LegendreP3 ||
                           c.head->builtin == Builtin::LegendreP4;
                const acb_struct* z = at(c.args.back());
                long type = legendre_type(c);
                bool even_m = c.args.size() < 3 || (is_integer_number(c.args[1]) && c.args[1].kind() == Kind::Number &&
                                                    fmpz_is_even(fmpq_numref(num_of(c.args[1]).re())));
                if (isP && integer_order() && even_m) return false;             // a polynomial times (1 - z^2)^integer
                if (type == 3 || (!isP && type == 1)) return touches_real(z, -INFINITY, 1);
                return touches_real(z, -INFINITY, -1) || touches_real(z, 1, INFINITY);
            }
            case Builtin::EllipticK: case Builtin::EllipticE: return touches_real(x, 1, INFINITY);
            case Builtin::ExpIntegralEi: return touches_real(x, -INFINITY, 0);
            case Builtin::ProductLog: return touches_real(x, -INFINITY, -0.36787944117144233);   // (-inf, -1/e]
            case Builtin::ProductLog2: return true;
            case Builtin::CosIntegral: case Builtin::CoshIntegral: case Builtin::LogIntegral:
                return touches_real(x, -INFINITY, 0);
            case Builtin::PolyLog: return touches_real(at(c.args[1]), 1, INFINITY);
            case Builtin::ExpIntegralE: return touches_real(at(c.args[1]), -INFINITY, 0);
            case Builtin::GammaUpper: case Builtin::GammaRegularized:  // z^a: no cut for a positive integer a
                return !(integer_order() && num_of(c.args[0]).is_positive_real()) && touches_real(at(c.args[1]), -INFINITY, 0);
            case Builtin::EllipticPi: return touches_real(x, 1, INFINITY) || touches_real(at(c.args[1]), 1, INFINITY);
            case Builtin::EllipticF: case Builtin::EllipticEInc:
                return amplitude_cut(x, at(c.args[1]));
            case Builtin::EllipticPiInc:
                return amplitude_cut(at(c.args[1]), at(c.args[2])) || amplitude_cut(at(c.args[1]), x);
            case Builtin::JacobiAmplitude: return true;      // its branch choice is not analytic everywhere
            case Builtin::CarlsonRF: case Builtin::CarlsonRD: case Builtin::CarlsonRJ: case Builtin::CarlsonRC:
            case Builtin::CarlsonRG:                         // conservative: any argument on (-inf, 0]
                for (const Expr& v : c.args)
                    if (touches_real(at(v), -INFINITY, 0)) return true;
                return false;
            default: return false;
        }
    }

    void step(const Expr& n, acb_t r) {
        if (analytic_ && (is_predicate(n) || (n.kind() == Kind::Call &&
                                              as<CallNode>(n).head->special == Special::Piecewise))) {
            acb_indeterminate(r);           // conditions: not holomorphic across their boundaries
            return;
        }
        if (analytic_ && n.kind() == Kind::Call && maybe_not_holomorphic(as<CallNode>(n))) {
            acb_indeterminate(r);
            return;
        }
        if (is_predicate(n)) {  // a predicate as a value: 1 or 0
            int t = truth(n);
            if (t < 0 && !box_) throw Undecided{};
            if (t < 0) hull_si(r, 0, 1);
            else acb_set_si(r, t);
            return;
        }
        if (n.kind() == Kind::Call && as<CallNode>(n).head->special == Special::Piecewise) {
            // the first branch whose condition holds; on a box, the hull of every branch that may be chosen
            auto& a = as<CallNode>(n).args;
            bool have = false;
            auto take = [&](const Expr& v) {
                ensure(v);
                if (have) acb_union(r, r, at(v), prec_);
                else acb_set(r, at(v));
                have = true;
            };
            for (size_t i = 0; i + 1 < a.size(); i += 2) {
                int t = truth(a[i + 1]);
                if (t < 0 && !box_) throw Undecided{};
                if (t == 0) continue;
                take(a[i]);
                if (t == 1) return;
            }
            take(a.back());
            return;
        }
        if (is_root_sum_node(n)) {
            root_sum(as<CallNode>(n), r);
            return;
        }
        switch (n.kind()) {
            case Kind::Number: set_num(r, num_of(n), prec_); return;
            case Kind::Constant:
                acb_zero(r);
                switch (as<ConstantNode>(n).id) {
                    case ConstantId::Pi: arb_const_pi(acb_realref(r), prec_); return;
                    case ConstantId::E: arb_const_e(acb_realref(r), prec_); return;
                    case ConstantId::EulerGamma: arb_const_euler(acb_realref(r), prec_); return;
                    case ConstantId::Catalan: arb_const_catalan(acb_realref(r), prec_); return;
                }
                return;
            case Kind::Symbol:
                throw UnsupportedDomainError("evaluate: free symbol '" + as<SymbolNode>(n).name +
                                             "'; substitute values first");
            case Kind::Add: {
                auto& a = as<AddNode>(n);
                Ball t, c;
                set_num(r, a.constant, prec_);
                for (size_t i = 0; i < a.terms.size(); ++i) {
                    set_num(c.v, a.coeffs[i], prec_);
                    acb_mul(t.v, c.v, at(a.terms[i]), prec_);
                    acb_add(r, r, t.v, prec_);
                }
                return;
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(n);
                set_num(r, m.coeff, prec_);
                for (auto& f : m.factors) acb_mul(r, r, at(f), prec_);
                return;
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(n);
                if (is_integer_number(p.exp)) acb_pow_fmpz(r, at(p.base), fmpq_numref(num_of(p.exp).re()), prec_);
                else acb_pow_analytic(r, at(p.base), at(p.exp), analytic_, prec_);
                return;
            }
            case Kind::Call: {
                auto& c = as<CallNode>(n);
                if (is_variadic(c, "eta")) {
                    if (c.args.size() > 2) certified_ = false;  // estimated tail (eta.hpp)
                    eta_acb(r, eta_indices(n, 1), at(c.args[0]), prec_);
                    return;
                }
                if (is_variadic(c, "mzv")) {  // Hölder convolution (polylog/mzv.cpp), batched in run()
                    acb_set_arb(r, mzv_vals_ + mzv_index_.at(n));
                    return;
                }
                if (c.head->special == Special::SVHPL || c.head->special == Special::SVMPL) {
                    Expr z;
                    SVWord w;
                    long sign;
                    if (!sv_call(n, z, w, sign)) {
                        if (c.head->special != Special::SVMPL) throw UnsupportedDomainError("evaluate: svhpl needs the letters 0 and 1");
                        svgpl_acb(r, std::vector<Expr>(c.args.begin() + 1, c.args.end()), c.args[0], at(c.args[0]), prec_);
                        return;
                    }
                    svhpl_acb(r, w, sign, at(c.args[0]), prec_);
                    return;
                }
                if (c.head->special == Special::SSum || c.head->special == Special::SSumEven ||
                    c.head->special == Special::SSumOdd) {
                    std::vector<int> a;
                    if (!polylog_indices(c.args, 1, a)) throw UnsupportedDomainError("evaluate: nested sums need integer indices");
                    if (!ssum_acb(r, a, c.head->special == Special::SSum ? 0 : c.head->special == Special::SSumEven ? 1 : -1,
                                  at(c.args[0]), prec_))
                        certified_ = false;  // estimated tail (polylog/ssum.hpp)
                    return;
                }
                if (c.head->special == Special::ZSum) {
                    if (!zsum_acb(r, c, at(c.args[0]), prec_)) certified_ = false;
                    return;
                }
                if (is_variadic(c, "hpl")) {
                    std::vector<int> a;
                    if (!polylog_indices(c.args, 1, a)) throw UnsupportedDomainError("evaluate: hpl needs integer indices");
                    polylog::hpl(r, a, at(c.args[0]), prec_);
                    return;
                }
                if (is_variadic(c, "mpl")) {
                    // Letters are identified as expressions; y is singular when it is one of them.
                    ExprMap<int> ids;
                    std::vector<Expr> distinct;
                    std::vector<std::vector<int>> word(1);
                    for (size_t i = 1; i < c.args.size(); ++i) {
                        auto it = ids.find(c.args[i]);
                        if (it == ids.end()) {
                            it = ids.emplace(c.args[i], (int)distinct.size()).first;
                            distinct.push_back(c.args[i]);
                        }
                        word[0].push_back(it->second);
                    }
                    acb_ptr lt = _acb_vec_init((slong)distinct.size());
                    for (size_t i = 0; i < distinct.size(); ++i) acb_set(lt + i, at(distinct[i]));
                    auto yl = ids.find(c.args[0]);
                    try {
                        polylog::mpl_batch(r, word, lt, (slong)distinct.size(), at(c.args[0]),
                                           yl == ids.end() ? -1 : yl->second, prec_);
                    } catch (...) {
                        _acb_vec_clear(lt, (slong)distinct.size());
                        throw;
                    }
                    _acb_vec_clear(lt, (slong)distinct.size());
                    return;
                }
                if (!c.head->is_derivative() && (c.head->special == Special::Min || c.head->special == Special::Max)) {
                    bool is_min = c.head->special == Special::Min;
                    acb_set(r, real_arg(at(c.args[0]), c.head->name));
                    for (size_t i = 1; i < c.args.size(); ++i) {
                        const acb_struct* a = real_arg(at(c.args[i]), c.head->name);
                        if (is_min) arb_min(acb_realref(r), acb_realref(r), acb_realref(a), prec_);
                        else arb_max(acb_realref(r), acb_realref(r), acb_realref(a), prec_);
                    }
                    return;
                }
                if (hypergeom::is_appell_head(c.head)) {  // hypergeom/appell.cpp (series or the Python hook)
                    hypergeom::appell_evaluate(r, c, [this](const Expr& v) { return at(v); }, prec_);
                    return;
                }
                if (hypergeom::is_hyper_head(c.head)) {  // hypergeom/numeric.cpp
                    hypergeom::evaluate(r, c, [this](const Expr& v) { return at(v); }, prec_);
                    return;
                }
                if (hypergeom::is_pfq_derivative_head(c.head) ||
                    (c.head->is_derivative() && hypergeom::is_hyper_head(c.head->base) &&
                     c.head->base->builtin != Builtin::HypergeometricU)) {  // HG4: parameter derivatives
                    hypergeom::evaluate_derivative(r, c, [this](const Expr& v) { return at(v); }, prec_);
                    return;
                }
                if (physics::is_special(c.head)) {
                    physics::evaluate(r, c, [this](const Expr& v) { return at(v); }, prec_);
                    return;
                }
                if (!c.head->is_derivative() && c.head->builtin == Builtin::None && c.head->special == Special::None &&
                    named_value(c, r))
                    return;
                if (c.head->is_derivative() || c.head->builtin == Builtin::None)
                    throw UnsupportedDomainError("evaluate: no numerical value for '" + c.head->name + "'");
                const acb_struct* x = at(c.args[0]);
                switch (c.head->builtin) {
                    case Builtin::Exp: acb_exp(r, x, prec_); return;
                    case Builtin::Log: acb_log_analytic(r, x, analytic_, prec_); return;
                    case Builtin::Sin: acb_sin(r, x, prec_); return;
                    case Builtin::Cos: acb_cos(r, x, prec_); return;
                    case Builtin::Tan: acb_tan(r, x, prec_); return;
                    case Builtin::Sinh: acb_sinh(r, x, prec_); return;
                    case Builtin::Cosh: acb_cosh(r, x, prec_); return;
                    case Builtin::Tanh: acb_tanh(r, x, prec_); return;
                    case Builtin::Sec: acb_sec(r, x, prec_); return;
                    case Builtin::Csc: acb_csc(r, x, prec_); return;
                    case Builtin::Cot: acb_cot(r, x, prec_); return;
                    case Builtin::Sech: acb_sech(r, x, prec_); return;
                    case Builtin::Csch: acb_csch(r, x, prec_); return;
                    case Builtin::Coth: acb_coth(r, x, prec_); return;
                    case Builtin::ASin: acb_asin(r, x, prec_); return;
                    case Builtin::ACos: acb_acos(r, x, prec_); return;
                    case Builtin::ATan: acb_atan(r, x, prec_); return;
                    case Builtin::ASinh: acb_asinh(r, x, prec_); return;
                    case Builtin::ACosh: acb_acosh(r, x, prec_); return;
                    case Builtin::ATanh: acb_atanh(r, x, prec_); return;
                    case Builtin::Gamma: acb_gamma(r, x, prec_); return;
                    case Builtin::Re: acb_set_arb(r, acb_realref(x)); return;
                    case Builtin::Im: acb_set_arb(r, acb_imagref(x)); return;
                    case Builtin::Conjugate: acb_conj(r, x); return;
                    case Builtin::Abs: acb_abs(acb_realref(r), x, prec_); arb_zero(acb_imagref(r)); return;
                    case Builtin::Arg:
                        // principal value in (-pi, pi]; undefined at 0, and not decided on a ball
                        // around a point of the negative real axis (the cut).
                        if (acb_is_zero(x)) throw UndefinedValueError("evaluate: arg(0) is undefined");
                        if (acb_contains_zero(x)) {
                            if (box_) throw Undecided{};   // the box contains the undefined point
                            throw NumericalPrecisionError("evaluate: arg: the argument cannot be separated from 0");
                        }
                        if (!box_ && arb_is_negative(acb_realref(x)) && arb_contains_zero(acb_imagref(x)) &&
                            !arb_is_zero(acb_imagref(x)))
                            throw NumericalPrecisionError("evaluate: arg: the argument lies on the cut (-inf, 0] within its error");
                        acb_arg(acb_realref(r), x, prec_);
                        arb_zero(acb_imagref(r));
                        return;
                    case Builtin::ATan2: {
                        const acb_struct* xx = at(c.args[1]);
                        if (!arb_is_zero(acb_imagref(x)) || !arb_is_zero(acb_imagref(xx)))
                            throw UnsupportedDomainError("evaluate: atan2 takes real arguments");
                        if (arb_is_zero(acb_realref(x)) && arb_is_zero(acb_realref(xx)))
                            throw UndefinedValueError("evaluate: atan2(0, 0) is undefined");
                        if (arb_contains_zero(acb_realref(xx)) && arb_contains_zero(acb_realref(x))) {
                            if (box_) throw Undecided{};
                            throw NumericalPrecisionError("evaluate: atan2: the point cannot be separated from (0, 0)");
                        }
                        if (!box_ && arb_is_negative(acb_realref(xx)) && arb_contains_zero(acb_realref(x)) &&
                            !arb_is_zero(acb_realref(x)))
                            throw NumericalPrecisionError("evaluate: atan2: the point lies on the cut y = 0, x < 0 within its error");
                        arb_atan2(acb_realref(r), acb_realref(x), acb_realref(xx), prec_);
                        arb_zero(acb_imagref(r));
                        return;
                    }
                    case Builtin::Floor: case Builtin::Ceil: case Builtin::Truncate: case Builtin::Round:
                    case Builtin::FractionalPart: {
                        // An integer value is only taken when the ball decides it; a ball across a jump
                        // is undecided (retried at higher precision).
                        const arb_struct* v = acb_realref(real_arg(x, c.head->name));
                        acb_zero(r);
                        if (box_ && !arb_is_exact(v) && arb_is_finite(v)) {
                            box_rounding(acb_realref(r), v, c.head->builtin);
                            return;
                        }
                        switch (c.head->builtin) {
                            case Builtin::Floor: arb_floor(acb_realref(r), v, prec_); break;
                            case Builtin::Ceil: arb_ceil(acb_realref(r), v, prec_); break;
                            case Builtin::Round: arb_nint(acb_realref(r), v, prec_); break;
                            default: arb_trunc(acb_realref(r), v, prec_);
                        }
                        if (!arb_is_exact(acb_realref(r)) && !box_) throw Undecided{};
                        if (c.head->builtin == Builtin::FractionalPart) arb_sub(acb_realref(r), v, acb_realref(r), prec_);
                        return;
                    }
                    case Builtin::Sign: case Builtin::UnitStep: {
                        const arb_struct* v = acb_realref(real_arg(x, c.head->name));
                        bool step = c.head->builtin == Builtin::UnitStep;
                        int s;
                        if (arb_is_zero(v)) s = step ? 1 : 0;
                        else if (arb_is_positive(v)) s = 1;
                        else if (arb_is_negative(v)) s = step ? 0 : -1;
                        else if (step && arb_is_nonnegative(v)) s = 1;
                        else if (!box_) throw Undecided{};
                        else {  // a box across 0: the hull of the possible values
                            if (step) hull_si(r, 0, 1);
                            else hull_si(r, arb_is_nonnegative(v) ? 0 : -1, arb_is_nonpositive(v) ? 0 : 1);
                            return;
                        }
                        acb_set_si(r, s);
                        return;
                    }
                    case Builtin::Erf: acb_hypgeom_erf(r, x, prec_); return;
                    case Builtin::Erfc: acb_hypgeom_erfc(r, x, prec_); return;
                    case Builtin::BesselJ: acb_hypgeom_bessel_j(r, x, at(c.args[1]), prec_); return;
                    case Builtin::BesselY: acb_hypgeom_bessel_y(r, x, at(c.args[1]), prec_); return;
                    case Builtin::BesselI: acb_hypgeom_bessel_i(r, x, at(c.args[1]), prec_); return;
                    case Builtin::BesselK: acb_hypgeom_bessel_k(r, x, at(c.args[1]), prec_); return;
                    case Builtin::AiryAi: acb_hypgeom_airy(r, nullptr, nullptr, nullptr, x, prec_); return;
                    case Builtin::AiryAiPrime: acb_hypgeom_airy(nullptr, r, nullptr, nullptr, x, prec_); return;
                    case Builtin::AiryBi: acb_hypgeom_airy(nullptr, nullptr, r, nullptr, x, prec_); return;
                    case Builtin::AiryBiPrime: acb_hypgeom_airy(nullptr, nullptr, nullptr, r, x, prec_); return;
                    case Builtin::LegendreP: case Builtin::LegendreP3: case Builtin::LegendreP4:
                    case Builtin::LegendreQ: case Builtin::LegendreQ3: case Builtin::LegendreQ4: {
                        bool isP = c.head->builtin == Builtin::LegendreP || c.head->builtin == Builtin::LegendreP3 ||
                                   c.head->builtin == Builtin::LegendreP4;
                        const acb_struct* z = at(c.args.back());
                        long type = legendre_type(c);
                        int arb_type = type == 3 ? 1 : 0;           // Arb: 0 = Ferrers form, 1 = Hobson form
                        if (!isP && type == 1) arb_type = (arb_is_zero(acb_imagref(z)) && real_in_unit(z)) ? 0 : 1;
                        acb_t m0;
                        acb_init(m0);
                        const acb_struct* mp = c.args.size() >= 3 ? at(c.args[1]) : m0;
                        acb_hypgeom_legendre_p_or_q(isP, r, x, mp, z, arb_type);
                        acb_clear(m0);
                        real_for_real(r, c);
                        return;
                    }
                    case Builtin::EllipticK: acb_elliptic_k(r, x, prec_); return;
                    case Builtin::EllipticE: acb_elliptic_e(r, x, prec_); return;
                    case Builtin::ExpIntegralEi: acb_hypgeom_ei(r, x, prec_); return;
                    case Builtin::ProductLog: case Builtin::ProductLog2: {
                        fmpz_t k;
                        fmpz_init(k);
                        if (c.head->builtin == Builtin::ProductLog2 &&
                            (!arb_is_zero(acb_imagref(x)) || !arb_get_unique_fmpz(k, acb_realref(x)))) {
                            fmpz_clear(k);
                            throw UnsupportedDomainError("evaluate: the branch of productLog must be an integer");
                        }
                        acb_lambertw(r, at(c.args.back()), k, 0, prec_);
                        fmpz_clear(k);
                        return;
                    }
                    case Builtin::SinIntegral: acb_hypgeom_si(r, x, prec_); return;
                    case Builtin::CosIntegral: acb_hypgeom_ci(r, x, prec_); return;
                    case Builtin::SinhIntegral: acb_hypgeom_shi(r, x, prec_); return;
                    case Builtin::CoshIntegral: acb_hypgeom_chi(r, x, prec_); return;
                    case Builtin::LogIntegral: acb_hypgeom_li(r, x, 0, prec_); return;
                    case Builtin::Erfi: acb_hypgeom_erfi(r, x, prec_); return;
                    case Builtin::FresnelS: acb_hypgeom_fresnel(r, nullptr, x, 1, prec_); return;
                    case Builtin::FresnelC: acb_hypgeom_fresnel(nullptr, r, x, 1, prec_); return;
                    case Builtin::PolyLog: acb_polylog(r, x, at(c.args[1]), prec_); return;
                    case Builtin::ExpIntegralE: acb_hypgeom_expint(r, x, at(c.args[1]), prec_); return;
                    case Builtin::EllipticF: acb_elliptic_f(r, x, at(c.args[1]), 0, prec_); return;
                    case Builtin::EllipticEInc: acb_elliptic_e_inc(r, x, at(c.args[1]), 0, prec_); return;
                    case Builtin::EllipticPi:  // n > 1 > m real: the Cauchy principal value (as Mathematica)
                        acb_elliptic_pi(r, x, at(c.args[1]), prec_);
                        if (real_where(x, 1, true) && real_where(at(c.args[1]), 1, false)) arb_zero(acb_imagref(r));
                        return;
                    case Builtin::EllipticPiInc: acb_elliptic_pi_inc(r, x, at(c.args[1]), at(c.args[2]), 0, prec_); return;
                    case Builtin::CarlsonRF: acb_elliptic_rf(r, x, at(c.args[1]), at(c.args[2]), 0, prec_); return;
                    case Builtin::CarlsonRD: acb_elliptic_rj(r, x, at(c.args[1]), at(c.args[2]), at(c.args[2]), 0, prec_); return;
                    case Builtin::CarlsonRJ:  // p < 0 with x, y, z >= 0: the principal value
                        acb_elliptic_rj(r, x, at(c.args[1]), at(c.args[2]), at(c.args[3]), 0, prec_);
                        if (real_where(at(c.args[3]), 0, false) && nonnegative(x) && nonnegative(at(c.args[1])) &&
                            nonnegative(at(c.args[2])))
                            arb_zero(acb_imagref(r));
                        return;
                    case Builtin::CarlsonRC:  // y < 0 <= x: the principal value
                        acb_elliptic_rf(r, x, at(c.args[1]), at(c.args[1]), 0, prec_);
                        if (real_where(at(c.args[1]), 0, false) && nonnegative(x)) arb_zero(acb_imagref(r));
                        return;
                    case Builtin::CarlsonRG: acb_elliptic_rg(r, x, at(c.args[1]), at(c.args[2]), 0, prec_); return;
                    case Builtin::JacobiSN: case Builtin::JacobiCN: case Builtin::JacobiDN: {
                        acb_t s, cc, d;
                        acb_init(s);
                        acb_init(cc);
                        acb_init(d);
                        jacobi_sn_cn_dn(s, cc, d, x, at(c.args[1]), prec_);
                        Builtin b = c.head->builtin;
                        acb_set(r, b == Builtin::JacobiSN ? s : b == Builtin::JacobiCN ? cc : d);
                        acb_clear(s);
                        acb_clear(cc);
                        acb_clear(d);
                        real_for_real(r, c);
                        return;
                    }
                    case Builtin::JacobiAmplitude:
                        jacobi_am(r, x, at(c.args[1]), prec_);
                        real_for_real(r, c);
                        return;
                    case Builtin::WeierstrassP: case Builtin::WeierstrassPPrime: case Builtin::WeierstrassZeta:
                    case Builtin::WeierstrassSigma: {
                        // on omega (Z + tau Z): p(u) = p(u/omega; tau)/omega^2, p' / omega^3, zeta / omega, sigma * omega
                        acb_t om, tau, z;
                        acb_init(om);
                        acb_init(tau);
                        acb_init(z);
                        try {
                            weierstrass_lattice(om, tau, at(c.args[1]), at(c.args[2]), prec_);
                        } catch (...) {
                            acb_clear(om);
                            acb_clear(tau);
                            acb_clear(z);
                            throw;
                        }
                        acb_div(z, x, om, prec_);
                        switch (c.head->builtin) {
                            case Builtin::WeierstrassP:
                                acb_elliptic_p(r, z, tau, prec_);
                                acb_pow_si(om, om, -2, prec_);
                                break;
                            case Builtin::WeierstrassPPrime:
                                acb_elliptic_p_prime(r, z, tau, prec_);
                                acb_pow_si(om, om, -3, prec_);
                                break;
                            case Builtin::WeierstrassZeta:
                                acb_elliptic_zeta(r, z, tau, prec_);
                                acb_inv(om, om, prec_);
                                break;
                            default:
                                acb_elliptic_sigma(r, z, tau, prec_);
                        }
                        acb_mul(r, r, om, prec_);
                        acb_clear(om);
                        acb_clear(tau);
                        acb_clear(z);
                        real_for_real(r, c);
                        return;
                    }
                    case Builtin::ParabolicCylinderD: parabolic_cylinder_d(r, x, at(c.args[1])); return;
                    case Builtin::GammaUpper: acb_hypgeom_gamma_upper(r, x, at(c.args[1]), 0, prec_); return;
                    case Builtin::GammaRegularized: acb_hypgeom_gamma_upper(r, x, at(c.args[1]), 1, prec_); return;
                    case Builtin::Zeta: acb_zeta(r, x, prec_); return;
                    case Builtin::PolyGamma: acb_polygamma(r, x, at(c.args[1]), prec_); return;
                    case Builtin::StieltjesGamma: {
                        const Expr& n = c.args[0];
                        if (!is_integer_number(n) || num_of(n).is_negative_real())
                            throw UnsupportedDomainError("evaluate: stieltjesGamma needs a non-negative integer");
                        acb_t one;
                        acb_init(one);
                        acb_one(one);
                        acb_dirichlet_stieltjes(r, fmpq_numref(num_of(n).re()), one, prec_);
                        acb_clear(one);
                        return;
                    }
                    default: break;
                }
                throw UnsupportedDomainError("evaluate: no numerical value for '" + c.head->name + "'");
            }
            default:
                throw UnsupportedDomainError("evaluate: unsupported node");
        }
    }

    slong prec_;
    bool box_ = false;
    bool analytic_ = false;
    std::deque<Ball> balls_;
    ExprMap<size_t> index_;
    ExprMap<int> truth_;
    ExprMap<size_t> mzv_index_;
    arb_ptr mzv_vals_ = nullptr;
    bool certified_ = true;
};

std::string mid_str(const arb_t x, long digits) {
    char* s = arb_get_str(x, digits, ARB_STR_NO_RADIUS);
    std::string r(s);
    flint_free(s);
    return r;
}

}  // namespace

void evaluate_acb(acb_t out, const Expr& e, long digits) {
    WOLFSYMB_CITE("Johansson2017Arb");
    if (digits < 1 || digits > 100000) throw UnsupportedDomainError("evaluate: digits must be between 1 and 100000");
    slong want = (slong)std::ceil(digits * 3.3219280948873623) + 4;
    slong prec = want + 32;
    for (int attempt = 0; attempt < 8; ++attempt, prec *= 2) {
        try {
            Evaluator(prec).run(e, out);
        } catch (const Undecided&) {
            continue;
        }
        if (ball_accurate(out, want)) return;
    }
    throw NumericalPrecisionError("evaluate: could not reach " + std::to_string(digits) +
                                  " digits (or a condition could not be decided)");
}

void evaluate_acb_at(const Expr& e, acb_t out, slong prec) {
    try {
        Evaluator(prec).run(e, out);
    } catch (const Undecided&) {
        throw NumericalPrecisionError("evaluate: a condition cannot be decided at this precision");
    }
}

int truth_arb(const Expr& e, long digits) {
    slong prec = (slong)std::ceil(digits * 3.3219280948873623) + 36;
    for (int attempt = 0; attempt < 6; ++attempt, prec *= 2) {
        Evaluator ev(prec);
        ev.prepare(e);
        int t = ev.truth(e);
        if (t >= 0) return t;
    }
    return -1;
}

// max(rad re, rad im) exactly as "m e" (= m * 2^e) -- radii of any magnitude (a double saturates)
static std::string radius_exact_str(const acb_t z) {
    mag_t m;
    mag_init(m);
    mag_max(m, arb_radref(acb_realref(z)), arb_radref(acb_imagref(z)));
    std::string out;
    if (mag_is_inf(m)) {
        out = "inf";
    } else if (mag_is_zero(m)) {
        out = "0 0";
    } else {
        arf_t f;
        fmpz_t man, ex;
        arf_init(f);
        fmpz_init(man);
        fmpz_init(ex);
        arf_set_mag(f, m);
        arf_get_fmpz_2exp(man, ex, f);
        char* a = fmpz_get_str(nullptr, 10, man);
        char* b = fmpz_get_str(nullptr, 10, ex);
        out = std::string(a) + " " + b;
        flint_free(a);
        flint_free(b);
        fmpz_clear(man);
        fmpz_clear(ex);
        arf_clear(f);
    }
    mag_clear(m);
    return out;
}

BallResult ball_result(const acb_t z, long digits) {
    BallResult r;
    r.digits = digits;
    r.real = mid_str(acb_realref(z), digits);
    r.imag = mid_str(acb_imagref(z), digits);
    r.real_d = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    r.imag_d = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    r.radius = std::max(mag_get_d(arb_radref(acb_realref(z))), mag_get_d(arb_radref(acb_imagref(z))));
    r.radius_exact = radius_exact_str(z);
    return r;
}

bool ball_accurate(const acb_t z, slong want) {
    if (acb_is_zero(z) || acb_rel_accuracy_bits(z) >= want) return true;
    // A ball around zero whose radius is below 2^-want counts as zero.
    if (!acb_contains_zero(z)) return false;
    mag_t m;
    mag_init(m);
    acb_get_mag(m, z);
    bool ok = mag_cmp_2exp_si(m, -want) < 0;
    mag_clear(m);
    return ok;
}

namespace {

// Why an output has no numerical value at any point: a symbol that is not an input, a declared
// function, a derivative head or a noncommutative product (empty if it has one).
std::string unsupported_reason(const Expr& out, const ExprSet& inputs) {
    for (const Expr& n : free_symbols(out))  // (not the symbols bound by rootSum)
        if (!inputs.count(n)) return "free symbol '" + as<SymbolNode>(n).name + "' is not an input";
    for (const Expr& n : postorder(out)) {
        if (n.kind() != Kind::Call) continue;
        const Head* h = as<CallNode>(n).head;
        if (physics::numeric_derivative(h)) continue;
        if (h->is_derivative()) return "no numerical value for the derivative of '" + h->name + "'";
        if (h->special == Special::NCMul) return "no numerical value for a noncommutative product";
        if (h->builtin == Builtin::None && h->special == Special::None)
            return "no numerical value for the declared function '" + h->name + "'";
    }
    return "";
}

bool has_estimated_tail(const Expr& out) {  // eta words of depth >= 2, harmonic sums (certified = false)
    for (const Expr& n : postorder(out)) {
        if (n.kind() != Kind::Call) continue;
        Special s = as<CallNode>(n).head->special;
        if (is_variadic(as<CallNode>(n), "eta") && as<CallNode>(n).args.size() > 2) return true;
        if (s == Special::SSum || s == Special::SSumEven || s == Special::SSumOdd || s == Special::ZSum) return true;
    }
    return false;
}

}  // namespace

std::vector<std::vector<BatchValue>> evaluate_batch(const std::vector<Expr>& outputs, const std::vector<Expr>& inputs,
                                                    const std::vector<std::vector<Expr>>& points, long digits) {
    if (digits < 1 || digits > 100000) throw UnsupportedDomainError("evaluate_batch: digits must be between 1 and 100000");
    ExprSet inset;
    for (const Expr& v : inputs) {
        if (v.kind() != Kind::Symbol) throw UnsupportedDomainError("evaluate_batch: inputs must be symbols");
        inset.insert(v);
    }
    for (const auto& row : points)
        if (row.size() != inputs.size())
            throw ArityError("evaluate_batch: each point needs " + std::to_string(inputs.size()) + " values");
    const size_t nout = outputs.size();
    std::vector<std::string> reason(nout);
    std::vector<bool> certified(nout);
    for (size_t j = 0; j < nout; ++j) {
        reason[j] = unsupported_reason(outputs[j], inset);
        certified[j] = !has_estimated_tail(outputs[j]);
    }
    const slong want = (slong)std::ceil(digits * 3.3219280948873623) + 4;
    const int attempts = 8, nonfinite_after = 3;   // a value still non-finite after 3 precisions: a singular point
    std::vector<std::vector<BatchValue>> result(points.size(), std::vector<BatchValue>(nout));
    auto give_up = [&](BatchValue& b, const acb_struct* v, BatchStatus s, const std::string& why) {
        b.status = s;
        b.message = why;
        if (v && acb_is_finite(v)) b.ball = ball_result(v, digits);
        else b.ball.real_d = b.ball.imag_d = NAN, b.ball.radius = INFINITY;
    };
    try {
        for (size_t p = 0; p < points.size(); ++p) {
            check_deadline();
            auto& row = result[p];
            std::vector<size_t> pending;
            for (size_t j = 0; j < nout; ++j) {
                if (reason[j].empty()) pending.push_back(j);
                else row[j].status = BatchStatus::Unsupported, row[j].message = reason[j];
            }
            std::vector<int> nonfinite(nout, 0);
            slong prec = want + 32;
            for (int attempt = 0; attempt < attempts && !pending.empty(); ++attempt, prec *= 2) {
                bool last = attempt == attempts - 1;
                Evaluator ev(prec);
                try {
                    std::vector<Expr> roots = points[p];
                    for (size_t j : pending) roots.push_back(outputs[j]);
                    ev.prepare_all(roots);
                    for (size_t i = 0; i < inputs.size(); ++i) ev.bind(inputs[i], points[p][i]);
                } catch (const TimeBudgetExceeded&) {
                    throw;
                } catch (const Undecided&) {
                    if (last) for (size_t j : pending) give_up(row[j], nullptr, BatchStatus::PrecisionExhausted, "an input value cannot be decided");
                    continue;
                } catch (const Error& e) {
                    for (size_t j : pending) give_up(row[j], nullptr, BatchStatus::DomainInvalid, e.what());
                    break;
                }
                std::vector<size_t> still;
                for (size_t j : pending) {
                    try {
                        const acb_struct* v = ev.value(outputs[j]);
                        if (acb_is_finite(v) && ball_accurate(v, want)) {
                            row[j].status = BatchStatus::Finite;
                            row[j].ball = ball_result(v, digits);
                            row[j].ball.certified = certified[j];
                        } else if (!acb_is_finite(v) && (++nonfinite[j] >= nonfinite_after || last)) {
                            give_up(row[j], v, BatchStatus::Nonfinite, "the value is not finite (a pole or singular point)");
                        } else if (last) {
                            give_up(row[j], v, BatchStatus::PrecisionExhausted,
                                    "could not reach " + std::to_string(digits) + " digits");
                        } else {
                            still.push_back(j);
                        }
                    } catch (const TimeBudgetExceeded&) {
                        throw;
                    } catch (const Undecided&) {
                        if (last) give_up(row[j], nullptr, BatchStatus::PrecisionExhausted, "a condition cannot be decided");
                        else still.push_back(j);
                    } catch (const NumericalPrecisionError& e) {
                        if (last) give_up(row[j], nullptr, BatchStatus::PrecisionExhausted, e.what());
                        else still.push_back(j);
                    } catch (const ParameterPole& e) {       // a pole in a parameter (hypergeometric heads)
                        give_up(row[j], nullptr, BatchStatus::Nonfinite, e.what());
                    } catch (const NoCertifiedMethod& e) {   // no certified method at this point (hyper_eval's planner may have one)
                        give_up(row[j], nullptr, BatchStatus::Unsupported, e.what());
                    } catch (const Error& e) {   // undefined value (arg(0)), a real-only function at a non-real value, ...
                        give_up(row[j], nullptr, BatchStatus::DomainInvalid, e.what());
                    }
                }
                pending = std::move(still);
            }
        }
    } catch (const TimeBudgetExceeded&) {
        // the entries not reached keep the status Cancelled
    }
    return result;
}

namespace {

// Does some input occur more than once in the expression tree (counted through the DAG, capped at 2)?
bool repeated_input(const Expr& out, const ExprSet& inputs) {
    ExprMap<std::map<const Node*, int>> count;
    for (const Expr& n : postorder(out)) {
        std::map<const Node*, int> c;
        if (n.kind() == Kind::Symbol && inputs.count(n)) c[n.get()] = 1;
        for (const Expr& k : children(n))
            for (auto& [s, v] : count.at(k)) c[s] = std::min(2, c[s] + v);
        count.emplace(n, std::move(c));
    }
    for (auto& [s, v] : count.at(out))
        if (v > 1) return true;
    return false;
}

void outward(const arb_t x, double& lo, double& hi) {
    if (!arb_is_finite(x)) { lo = -INFINITY; hi = INFINITY; return; }
    arf_t b;
    arf_init(b);
    arb_get_lbound_arf(b, x, 64);
    lo = arf_get_d(b, ARF_RND_FLOOR);
    arb_get_ubound_arf(b, x, 64);
    hi = arf_get_d(b, ARF_RND_CEIL);
    arf_clear(b);
}

}  // namespace

BoxResult evaluate_box(const std::vector<Expr>& outputs, const std::vector<Expr>& inputs,
                       const std::vector<std::vector<std::vector<Expr>>>& boxes, long prec) {
    if (prec < 16 || prec > 100000) throw UnsupportedDomainError("evaluate_box: prec must be between 16 and 100000 bits");
    ExprSet inset;
    for (const Expr& v : inputs) {
        if (v.kind() != Kind::Symbol) throw UnsupportedDomainError("evaluate_box: inputs must be symbols");
        inset.insert(v);
    }
    BoxResult res;
    const size_t nout = outputs.size();
    std::vector<std::string> reason(nout);
    for (size_t j = 0; j < nout; ++j) {
        reason[j] = unsupported_reason(outputs[j], inset);
        res.dependency.push_back(repeated_input(outputs[j], inset));
    }
    // Each side as a ball containing [lo, hi]: endpoints rounded outward, exact for dyadic bounds
    // ([0, 1] stays [0, 1], so floor on it is not widened below 0).
    auto side = [&](arb_t out, const Expr& lo, const Expr& hi) {
        if (!is_number(lo) || !is_number(hi) || !num_of(lo).is_real() || !num_of(hi).is_real())
            throw UnsupportedDomainError("evaluate_box: interval bounds must be real numbers");
        if (num_of(lo).compare(num_of(hi)) > 0) throw UnsupportedDomainError("evaluate_box: an interval has lo > hi");
        arf_t a, b;
        arf_init(a);
        arf_init(b);
        arf_set_fmpq(a, num_of(lo).re(), prec, ARF_RND_FLOOR);
        arf_set_fmpq(b, num_of(hi).re(), prec, ARF_RND_CEIL);
        set_interval_exact(out, a, b);
        arf_clear(a);
        arf_clear(b);
    };
    res.values.assign(boxes.size(), std::vector<BoxValue>(nout));
    try {
        for (size_t p = 0; p < boxes.size(); ++p) {
            check_deadline();
            const auto& box = boxes[p];
            if (box.size() != inputs.size())
                throw ArityError("evaluate_box: each box needs " + std::to_string(inputs.size()) + " intervals");
            auto& row = res.values[p];
            Evaluator ev(prec, true);
            std::vector<Expr> roots;
            for (size_t j = 0; j < nout; ++j)
                if (reason[j].empty()) roots.push_back(outputs[j]);
            ev.prepare_all(roots);
            for (size_t i = 0; i < inputs.size(); ++i) {
                const auto& iv = box[i];   // (lo, hi) or (re_lo, re_hi, im_lo, im_hi)
                if (iv.size() != 2 && iv.size() != 4) throw UnsupportedDomainError("evaluate_box: an interval has 2 or 4 bounds");
                Ball b;
                side(acb_realref(b.v), iv[0], iv[1]);
                if (iv.size() == 4) side(acb_imagref(b.v), iv[2], iv[3]);
                ev.bind_ball(inputs[i], b.v);
            }
            for (size_t j = 0; j < nout; ++j) {
                BoxValue& v = row[j];
                if (!reason[j].empty()) { v.status = BoxStatus::Unsupported; v.message = reason[j]; continue; }
                try {
                    const acb_struct* z = ev.value(outputs[j]);
                    outward(acb_realref(z), v.re_lo, v.re_hi);
                    outward(acb_imagref(z), v.im_lo, v.im_hi);
                    if (acb_is_finite(z)) {
                        v.status = BoxStatus::Certified;
                    } else {
                        v.status = BoxStatus::Unknown;
                        v.message = "no finite enclosure: a pole or singular point may lie in the box";
                    }
                } catch (const TimeBudgetExceeded&) {
                    throw;
                } catch (const Undecided&) {
                    v.status = BoxStatus::Unknown;
                    v.message = "the box contains an undefined point or values off the real axis of a real-only function";
                } catch (const NumericalPrecisionError& e) {
                    v.status = BoxStatus::Unknown;
                    v.message = e.what();
                } catch (const Error& e) {
                    v.status = BoxStatus::DomainInvalid;
                    v.message = e.what();
                }
            }
        }
    } catch (const TimeBudgetExceeded&) {
        // boxes not reached keep the status Unresolved
    }
    return res;
}

namespace {

struct Integrand {
    Expr f, x;
};

// The integrand at a ball for Arb's integrator; order 1 asks for certified holomorphy as well. A failure
// (an undefined value, an error) is a non-finite value: the integrator then subdivides or bounds directly.
int integrand_callback(acb_ptr out, const acb_t inp, void* param, slong order, slong prec) {
    auto* in = static_cast<Integrand*>(param);
    try {
        Evaluator ev(prec);
        ev.set_analytic(order == 1);
        ev.bind_ball(in->x, inp);
        acb_set(out, ev.value(in->f));
    } catch (...) {
        acb_indeterminate(out);
    }
    return 0;
}

}  // namespace

IntegralResult integrate_arb(const Expr& f, const Expr& x, const Expr& a, const Expr& b, long digits) {
    if (digits < 1 || digits > 10000) throw UnsupportedDomainError("integrate: digits must be between 1 and 10000");
    if (x.kind() != Kind::Symbol) throw UnsupportedDomainError("integrate: the variable must be a symbol");
    const slong want = (slong)std::ceil(digits * 3.3219280948873623) + 4;
    Integrand in{f, x};
    IntegralResult out;
    slong prec = want + 32;
    for (int attempt = 0; attempt < 4; ++attempt, prec *= 2) {
        check_deadline();
        Ball A, B, r;
        evaluate_acb_at(a, A.v, prec);
        evaluate_acb_at(b, B.v, prec);
        mag_t tol;
        mag_init(tol);
        mag_set_ui_2exp_si(tol, 1, -want);
        acb_calc_integrate_opt_t opt;
        acb_calc_integrate_opt_init(opt);
        opt->eval_limit = 100000 << attempt;     // a non-holomorphic or singular integrand fails fast
        opt->depth_limit = 120;
        int status = acb_calc_integrate(r.v, integrand_callback, &in, A.v, B.v, want, tol, opt, prec);
        mag_clear(tol);
        out.converged = status == ARB_CALC_SUCCESS;
        if (acb_is_finite(r.v) && ball_accurate(r.v, want)) {
            out.ball = ball_result(r.v, digits);
            out.accurate = true;
            return out;
        }
        if (acb_is_finite(r.v)) out.ball = ball_result(r.v, digits);
    }
    out.accurate = false;
    return out;
}

namespace {

// |f| |w| < 2^-cut for the enclosures f and w.
bool negligible(const acb_t f, const acb_t w, slong cut) {
    mag_t mf, mw;
    mag_init(mf);
    mag_init(mw);
    acb_get_mag(mf, f);
    acb_get_mag(mw, w);
    mag_mul(mf, mf, mw);
    bool small = mag_cmp_2exp_si(mf, -cut) < 0;
    mag_clear(mf);
    mag_clear(mw);
    return small;
}

// Double-exponential quadrature (not certified): the sum over t = k h of w(t) f(x(t)), refining h until two
// levels agree. `point` sets x and the weight w for a given t; a term whose weight is below 2^-cut is
// dropped (also when f is not finite there: an endpoint singularity too close to evaluate).
template <class Point>
IntegralResult de_quadrature(const Expr& f, const Expr& x, long digits, Point point) {
    const slong want = (slong)std::ceil(digits * 3.3219280948873623) + 4;
    const slong prec = want + 64;
    const slong cut = want + 40;
    IntegralResult out;
    Ball sum, prev, I, term, xt, wt, fv, diff;
    acb_zero(sum.v);
    bool have_prev = false;
    for (int level = 0; level <= 12; ++level) {
        check_deadline();
        arb_t h, t;
        arb_init(h);
        arb_init(t);
        arb_one(h);
        arb_mul_2exp_si(h, h, -level - 1);                 // h = 2^-(level+1)
        bool failed = false;
        for (int dir : {1, -1}) {
            int quiet = 0;
            for (long k = (level == 0 ? (dir > 0 ? 0 : 1) : 1); k < 200000; k += (level == 0 ? 1 : 2)) {
                arb_mul_si(t, h, dir * k, prec);
                point(xt.v, wt.v, t, prec);
                bool tiny = false;                   // the weight is negligible: |w| < 2^-cut
                if (acb_is_finite(wt.v)) {
                    mag_t mw;
                    mag_init(mw);
                    acb_get_mag(mw, wt.v);
                    tiny = mag_cmp_2exp_si(mw, -cut) < 0;
                    mag_clear(mw);
                }
                bool ok = true;
                try {
                    // more precision for a value that lost accuracy (cancellation inside a special
                    // function), up to 4x
                    // the node at its exact midpoint: some functions have poor enclosures on balls (Arb's
                    // Bessel K and Y at large arguments), and moving a node by 2^-prec is negligible here
                    acb_get_mid(xt.v, xt.v);
                    for (slong p2 = prec; p2 <= 8 * prec; p2 *= 2) {
                        Evaluator ev(p2);
                        ev.bind_ball(x, xt.v);
                        acb_set(fv.v, ev.value(f));
                        ok = acb_is_finite(fv.v);
                        if (!ok || acb_rel_accuracy_bits(fv.v) >= want + 8) break;
                        if (acb_contains_zero(fv.v) && negligible(fv.v, wt.v, cut)) break;
                    }
                } catch (...) {
                    ok = false;
                }
                if (!ok) {
                    if (tiny) break;                                  // the endpoint is reached
                    failed = true;
                    break;
                }
                if (acb_contains_zero(fv.v) && negligible(fv.v, wt.v, cut)) {
                    // f indistinguishable from 0 and the term below 2^-cut (a decayed tail with a loose
                    // enclosure, K0(10^30) = [0 +- 1e-51]): no contribution, and quiet
                    quiet += 1;
                    if (quiet >= 3) break;
                    continue;
                }
                acb_mul(term.v, wt.v, fv.v, prec);
                acb_add(sum.v, sum.v, term.v, prec);
                mag_t m;
                mag_init(m);
                acb_get_mag(m, term.v);
                bool small = mag_cmp_2exp_si(m, -cut) < 0;
                mag_clear(m);
                quiet = small ? quiet + 1 : 0;
                if (quiet >= 3) break;
            }
            if (failed) break;
        }
        if (failed) {
            arb_clear(h);
            arb_clear(t);
            out.converged = false;
            return out;
        }
        acb_mul_arb(I.v, sum.v, h, prec);
        if (have_prev) {
            acb_sub(diff.v, I.v, prev.v, prec);
            mag_t e, scale;
            mag_init(e);
            mag_init(scale);
            acb_get_mag(e, diff.v);
            acb_get_mag(scale, I.v);
            if (mag_cmp_2exp_si(scale, 0) < 0) mag_one(scale);
            mag_mul_2exp_si(scale, scale, -want);
            bool done = mag_cmp(e, scale) <= 0;
            if (done) {
                // the next refinement error is about the square of this one: report |diff| as the radius
                mag_add(arb_radref(acb_realref(I.v)), arb_radref(acb_realref(I.v)), e);
                out.ball = ball_result(I.v, digits);
                out.accurate = true;
                out.converged = true;
                mag_clear(e);
                mag_clear(scale);
                arb_clear(h);
                arb_clear(t);
                return out;
            }
            mag_clear(e);
            mag_clear(scale);
        }
        acb_set(prev.v, I.v);
        have_prev = true;
        arb_clear(h);
        arb_clear(t);
    }
    if (acb_is_finite(I.v)) out.ball = ball_result(I.v, digits);
    return out;
}

}  // namespace

IntegralResult integrate_de(const Expr& f, const Expr& x, const Expr& a, const Expr& b, long digits) {
    const slong prec = (slong)std::ceil(digits * 3.3219280948873623) + 68;
    Ball A, B, D;
    evaluate_acb_at(a, A.v, prec);
    evaluate_acb_at(b, B.v, prec);
    acb_sub(D.v, B.v, A.v, prec);
    // tanh-sinh: u = pi/2 sinh t, sigma = 1/(1 + e^(-2u)), x = a + (b - a) sigma,
    // dx/dt = (b - a) sigma (1 - sigma) * 2 * pi/2 cosh t
    return de_quadrature(f, x, digits, [&](acb_t xt, acb_t wt, const arb_t t, slong p) {
        arb_t u, e, sg, w, c;
        arb_init(u); arb_init(e); arb_init(sg); arb_init(w); arb_init(c);
        arb_sinh(u, t, p);
        arb_const_pi(c, p);
        arb_mul(u, u, c, p);
        arb_mul_2exp_si(u, u, -1);
        arb_mul_2exp_si(e, u, 1);
        arb_neg(e, e);
        arb_exp(e, e, p);                       // e^(-2u)
        arb_add_ui(sg, e, 1, p);
        arb_inv(sg, sg, p);                     // sigma
        arb_sub_ui(w, sg, 1, p);
        arb_neg(w, w);                          // 1 - sigma
        arb_mul(w, w, sg, p);
        arb_cosh(c, t, p);
        arb_mul(w, w, c, p);
        arb_const_pi(c, p);
        arb_mul(w, w, c, p);                    // sigma (1 - sigma) pi cosh t
        acb_mul_arb(xt, D.v, sg, p);
        acb_add(xt, xt, A.v, p);
        acb_mul_arb(wt, D.v, w, p);
        arb_clear(u); arb_clear(e); arb_clear(sg); arb_clear(w); arb_clear(c);
    });
}

IntegralResult integrate_de_infinite(const Expr& f, const Expr& x, const Expr& a, long digits) {
    const slong prec = (slong)std::ceil(digits * 3.3219280948873623) + 68;
    Ball A;
    evaluate_acb_at(a, A.v, prec);
    // exp-sinh: x = a + exp(pi/2 sinh t), dx/dt = pi/2 cosh t exp(pi/2 sinh t)
    return de_quadrature(f, x, digits, [&](acb_t xt, acb_t wt, const arb_t t, slong p) {
        arb_t u, c, w;
        arb_init(u); arb_init(c); arb_init(w);
        arb_sinh(u, t, p);
        arb_const_pi(c, p);
        arb_mul(u, u, c, p);
        arb_mul_2exp_si(u, u, -1);
        arb_exp(u, u, p);
        acb_set_arb(xt, u);
        acb_add(xt, xt, A.v, p);
        arb_cosh(w, t, p);
        arb_mul(w, w, c, p);
        arb_mul_2exp_si(w, w, -1);
        arb_mul(w, w, u, p);
        acb_set_arb(wt, w);
        arb_clear(u); arb_clear(c); arb_clear(w);
    });
}

BallResult evaluate_arb(const Expr& e, long digits) {
    WOLFSYMB_CITE("Johansson2017Arb");
    if (digits < 1 || digits > 100000) throw UnsupportedDomainError("evaluate: digits must be between 1 and 100000");
    slong want = (slong)std::ceil(digits * 3.3219280948873623) + 4;
    slong prec = want + 32;
    Ball z;
    for (int attempt = 0; attempt < 8; ++attempt, prec *= 2) {
        Evaluator ev(prec);
        try {
            ev.run(e, z.v);
        } catch (const Undecided&) {
            continue;
        }
        if (ball_accurate(z.v, want)) {
            BallResult r = ball_result(z.v, digits);
            r.certified = ev.certified();
            return r;
        }
    }
    throw NumericalPrecisionError("evaluate: could not reach " + std::to_string(digits) +
                                  " digits (the value may be exactly zero, singular or ill-conditioned)");
}

BallDoubles evaluate_arb_doubles(const Expr& e, long digits) {
    WOLFSYMB_CITE("Johansson2017Arb");
    if (digits < 1 || digits > 100000) throw UnsupportedDomainError("evaluate: digits must be between 1 and 100000");
    slong want = (slong)std::ceil(digits * 3.3219280948873623) + 4;
    slong prec = want + 32;
    Ball z;
    for (int attempt = 0; attempt < 8; ++attempt, prec *= 2) {
        Evaluator ev(prec);
        try {
            ev.run(e, z.v);
        } catch (const Undecided&) {
            continue;
        }
        if (ball_accurate(z.v, want)) {
            BallDoubles r;
            r.real_d = arf_get_d(arb_midref(acb_realref(z.v)), ARF_RND_NEAR);
            r.imag_d = arf_get_d(arb_midref(acb_imagref(z.v)), ARF_RND_NEAR);
            r.radius = std::max(mag_get_d(arb_radref(acb_realref(z.v))), mag_get_d(arb_radref(acb_imagref(z.v))));
            r.certified = ev.certified();
            return r;
        }
    }
    throw NumericalPrecisionError("evaluate: could not reach " + std::to_string(digits) +
                                  " digits (the value may be exactly zero, singular or ill-conditioned)");
}

}  // namespace wolfsymb
