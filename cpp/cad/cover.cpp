// Cylindrical algebraic coverings (see cover.hpp).
#include "cad/cover.hpp"

#include <flint/acb.h>
#include <flint/acb_poly.h>
#include <flint/arb_fmpz_poly.h>
#include <flint/arb_mat.h>
#include <flint/arf.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/qqbar.h>

#include <algorithm>
#include <deque>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <unordered_map>

#include "cad/field.hpp"
#include "cad/mpoly.hpp"
#include "core/deadline.hpp"

namespace wolfsymb::cad {

namespace {

using detail::MP;
using detail::Projector;

constexpr slong kPrec0 = 64;
constexpr slong kNumericMax = 512;
constexpr long kMaxSamples = 200000;

bool mid_less(const arb_t a, const arb_t b) { return arf_cmp(arb_midref(a), arb_midref(b)) < 0; }

// Real roots of sum c[i] x^i when every root is proved simple and isolated (as lift.cpp: Newton inclusion discs, a
// root is real when its disc meets the axis and its conjugate disc meets no other one). nullopt when not proved.
std::optional<std::vector<Ab>> isolate_simple(const std::vector<Ab>& c, slong prec) {
    slong d = (slong)c.size() - 1;
    std::vector<Ab> out;
    if (d <= 0) return out;
    if (arb_contains_zero(c[d].v)) return std::nullopt;
    if (d == 1) {
        out.emplace_back();
        arb_div(out[0].v, c[0].v, c[1].v, prec);
        arb_neg(out[0].v, out[0].v);
        if (!arb_is_finite(out[0].v)) return std::nullopt;
        return out;
    }
    if (d == 2) {
        // the discriminant decides: both roots real and simple (D > 0) or not real (D < 0) for the whole family
        Ab D, t;
        arb_sqr(D.v, c[1].v, prec);
        arb_mul(t.v, c[2].v, c[0].v, prec);
        arb_mul_2exp_si(t.v, t.v, 2);
        arb_sub(D.v, D.v, t.v, prec);
        if (arb_contains_zero(D.v)) return std::nullopt;
        if (arb_is_negative(D.v)) return out;
        arb_sqrt(D.v, D.v, prec);
        arb_mul_2exp_si(t.v, c[2].v, 1);
        for (int sgn : {-1, 1}) {
            out.emplace_back();
            if (sgn < 0) arb_neg(out.back().v, D.v);
            else arb_set(out.back().v, D.v);
            arb_sub(out.back().v, out.back().v, c[1].v, prec);
            arb_div(out.back().v, out.back().v, t.v, prec);
            if (!arb_is_finite(out.back().v)) return std::nullopt;
        }
        std::sort(out.begin(), out.end(), [](const Ab& a, const Ab& b) { return mid_less(a.v, b.v); });
        if (arb_overlaps(out[0].v, out[1].v)) return std::nullopt;
        return out;
    }
    acb_poly_t P;
    acb_poly_init(P);
    acb_poly_fit_length(P, d + 1);
    for (slong i = 0; i <= d; ++i) acb_set_arb(P->coeffs + i, c[i].v);
    _acb_poly_set_length(P, d + 1);
    acb_ptr r = _acb_vec_init(d);
    slong iso = acb_poly_find_roots(r, P, nullptr, 0, prec);
    bool ok = iso == d;
    acb_t t;
    acb_init(t);
    for (slong i = 0; ok && i < d; ++i) {
        if (!arb_is_finite(acb_realref(r + i)) || !arb_is_finite(acb_imagref(r + i))) { ok = false; break; }
        if (!arb_contains_zero(acb_imagref(r + i))) continue;
        acb_conj(t, r + i);
        for (slong j = 0; j < d; ++j)
            if (j != i && acb_overlaps(t, r + j)) { ok = false; break; }
        if (!ok) break;
        out.emplace_back();
        arb_set(out.back().v, acb_realref(r + i));
    }
    acb_clear(t);
    _acb_vec_clear(r, d);
    acb_poly_clear(P);
    if (!ok) return std::nullopt;
    std::sort(out.begin(), out.end(), [](const Ab& a, const Ab& b) { return mid_less(a.v, b.v); });
    for (size_t i = 1; i < out.size(); ++i)
        if (arb_overlaps(out[i - 1].v, out[i].v)) return std::nullopt;
    return out;
}

// The first subresultant S_1 = s1 x + s0 of P and Q (degrees m, n >= 1, ball coefficients, leading ones nonzero).
// When min(m, n) = 1 it is the linear polynomial itself (up to a constant factor).
void subres1(const std::vector<Ab>& P0, const std::vector<Ab>& Q0, slong prec, Ab& s1, Ab& s0) {
    const std::vector<Ab>* P = &P0;
    const std::vector<Ab>* Q = &Q0;
    if (P->size() < Q->size()) std::swap(P, Q);
    slong m = (slong)P->size() - 1, n = (slong)Q->size() - 1;
    if (n == 1) {
        arb_set(s1.v, (*Q)[1].v);
        arb_set(s0.v, (*Q)[0].v);
        return;
    }
    slong N = m + n - 2;                 // rows: (n-1) shifts of P, (m-1) shifts of Q
    slong top = m + n - 2;               // highest power in the matrix
    arb_mat_t M;
    arb_mat_init(M, N, N);
    for (int which = 0; which < 2; ++which) {
        slong col_power = which == 0 ? 1 : 0;
        arb_mat_zero(M);
        slong row = 0;
        auto fill = [&](const std::vector<Ab>& A, slong deg, slong shifts) {
            for (slong i = shifts - 1; i >= 0; --i, ++row) {
                // columns 0..N-2: powers top .. 2; column N-1: col_power
                for (slong cidx = 0; cidx < N; ++cidx) {
                    slong pw = cidx < N - 1 ? top - cidx : col_power;
                    slong e = pw - i;
                    if (e >= 0 && e <= deg) arb_set(arb_mat_entry(M, row, cidx), A[e].v);
                }
            }
        };
        fill(*P, m, n - 1);
        fill(*Q, n, m - 1);
        arb_mat_det(which == 0 ? s1.v : s0.v, M, prec);
    }
    arb_mat_clear(M);
}

// Q = P / (x - r)^2 by two synthetic divisions; false when a remainder ball excludes zero (r is not a double root).
bool deflate2(const std::vector<Ab>& P, const arb_t r, slong prec, std::vector<Ab>& Q) {
    std::vector<Ab> cur = P;
    for (int pass = 0; pass < 2; ++pass) {
        slong d = (slong)cur.size() - 1;
        std::vector<Ab> b(d);
        arb_set(b[d - 1].v, cur[d].v);
        for (slong i = d - 1; i >= 1; --i) {
            arb_mul(b[i - 1].v, r, b[i].v, prec);
            arb_add(b[i - 1].v, b[i - 1].v, cur[i].v, prec);
        }
        Ab rem;
        arb_mul(rem.v, r, b[0].v, prec);
        arb_add(rem.v, rem.v, cur[0].v, prec);
        if (!arb_contains_zero(rem.v)) return false;
        cur = std::move(b);
    }
    Q = std::move(cur);
    return true;
}

struct Failed {
    std::string why;
};

struct Coef {
    std::vector<int> e;  // exponents of x_1..x_(level-1), per term
    std::vector<Fz> c;
};

struct PolyD {
    int level = 0, deg = 0;
    std::vector<Coef> coef;
    bool disc_done = false;
    std::vector<int> disc;
    std::vector<char> cdone, cconst, czero;
    std::vector<std::vector<int>> cfac;
    std::vector<std::unique_ptr<MP>> cmp;  // coefficient j as a polynomial (exact evaluation)
};

struct Coord {
    bool rat = true;
    Fq q;
    Qb a;
    Ab ball;
    slong prec = 0;
    int opoly = -1, oidx = -1;  // a root of this polynomial over the prefix (point samples)
    bool num = false;           // validated numeric: the root oidx of opoly, made exact only when needed
};

struct Root {
    Ab ball;
    Qb val;
    int mult = 1;
};

// Yun's squarefree decomposition of a stack polynomial over Q(alpha) (one irrational sample coordinate)
struct FieldParts {
    std::unique_ptr<detail::F1> K;
    std::vector<std::pair<detail::Pol<detail::F1>, int>> parts;
    int coord = -1;
};

struct RootList {
    bool nullified = false, exact = false;
    int lc_sign = 0, deg = 0;
    std::vector<Root> r;
    std::shared_ptr<FieldParts> field;  // roots isolated over the parts (multiple roots of any order)
};

// A real number at the current level: -oo / +oo, root idx of a level polynomial over the sample, or a coordinate.
struct Val {
    int inf = 0;
    int poly = -1, idx = -1;
    const Coord* c = nullptr;
};

struct Itv {
    Val lo, hi;
    bool point = false;
    std::vector<int> ord;  // projection factors among main and down: their orders must be invariant (McCallum)
    std::vector<int> L, U, main, down;
    int truth = -1;
};

struct LRes {
    int truth = 0;
    std::vector<Itv> iv;
};

class Cover {
public:
    Cover(int n, const std::vector<Terms>& atoms, const std::vector<std::pair<int, int>>& specs,
          const std::vector<TreeInput>& tree, const std::vector<int>& quant)
        : n_(n), P_(n), tree_(tree), quant_(quant) {
        if ((int)quant_.size() != n) throw UnsupportedDomainError("cad: covering needs one quantifier per variable");
        std::vector<std::pair<int, std::vector<std::pair<int, int>>>> fa;
        for (const Terms& t : atoms) {
            MP f(P_.ctx_);
            detail::terms_to_mpoly(f.v, t, n, P_.ctx_);
            int sign = 0;
            std::vector<int> exps;
            std::vector<int> ids = P_.add_factors(f.v, &sign, &exps);
            std::vector<std::pair<int, int>> fs;
            for (size_t i = 0; i < ids.size(); ++i) fs.push_back({ids[i], exps[i]});
            fa.push_back({sign, fs});
        }
        for (auto [ai, op] : specs) {
            AtomInput a;
            a.sign = fa.at(ai).first;
            a.factors = fa.at(ai).second;
            a.op = op;
            atoms_.push_back(std::move(a));
        }
        lev_polys_.assign(n + 2, {});
        std::set<int> seen;
        for (const AtomInput& a : atoms_)
            for (auto [f, e] : a.factors)
                if (seen.insert(f).second) lev_polys_[level(f)].push_back(f);
        rc_.assign(n + 2, {});
        sc_.assign(n + 2, {});
    }

    int run(std::vector<CoverCoord>* witness, bool generic) {
        generic_ = generic;
        bool all_exists = std::all_of(quant_.begin(), quant_.end(), [](int q) { return q == 1; });
        wit_ = all_exists ? witness : nullptr;
        LRes r = level(1, false);
        return r.truth;
    }

    CoverStats st;

private:
    int n_;
    Projector P_;
    std::deque<PolyD> pd_;
    std::map<std::pair<int, int>, std::vector<int>> res_;
    std::vector<AtomInput> atoms_;
    std::vector<TreeInput> tree_;
    std::vector<int> quant_;
    std::vector<std::vector<int>> lev_polys_;
    std::vector<Coord> s_;
    std::vector<std::unordered_map<int, RootList>> rc_;  // rc_[k]: roots of level-k polynomials over s_1..s_(k-1)
    std::vector<std::unordered_map<int, int>> sc_;       // sc_[k]: signs of level-k polynomials at s_1..s_k
    std::vector<CoverCoord>* wit_ = nullptr;
    bool generic_ = false;
    uint64_t rng_ = 0x2545F4914F6CDD1DULL;

    // ---------------------------------------------------------------------------------------------- polynomials

    int level(int p) const { return P_.levels_[p]; }

    std::string pstr(int p) const {
        std::vector<std::string> names;
        std::vector<const char*> vs;
        for (int i = 0; i < n_; ++i) names.push_back("x" + std::to_string(i + 1));
        for (auto& nm : names) vs.push_back(nm.c_str());
        char* c = fmpz_mpoly_get_str_pretty(P_.polys_[p].v, vs.data(), P_.ctx_);
        std::string r(c);
        flint_free(c);
        return r;
    }

    PolyD& pd(int p) {
        while ((int)pd_.size() <= p) {
            int id = (int)pd_.size();
            pd_.emplace_back();
            PolyD& d = pd_.back();
            const fmpz_mpoly_struct* F = P_.polys_[id].v;
            const fmpz_mpoly_ctx_struct* ctx = P_.ctx_;
            d.level = P_.levels_[id];
            int k = d.level;
            d.deg = (int)fmpz_mpoly_degree_si(F, k - 1, ctx);
            d.coef.resize(d.deg + 1);
            std::vector<ulong> e(n_);
            for (slong t = 0; t < fmpz_mpoly_length(F, ctx); ++t) {
                fmpz_mpoly_get_term_exp_ui(e.data(), F, t, ctx);
                Coef& cf = d.coef[e[k - 1]];
                for (int v = 0; v < k - 1; ++v) cf.e.push_back((int)e[v]);
                cf.c.emplace_back();
                fmpz_mpoly_get_term_coeff_fmpz(cf.c.back().v, F, t, ctx);
            }
            d.cdone.assign(d.deg + 1, 0);
            d.cconst.assign(d.deg + 1, 0);
            d.czero.assign(d.deg + 1, 0);
            d.cfac.assign(d.deg + 1, {});
            d.cmp.resize(d.deg + 1);
        }
        return pd_[p];
    }

    void coef_info(int p, int j) {
        PolyD& d0 = pd(p);
        if (d0.cdone[j]) return;
        MP C(P_.ctx_);
        slong var = d0.level - 1;
        ulong e = (ulong)j;
        fmpz_mpoly_get_coeff_vars_ui(C.v, P_.polys_[p].v, &var, &e, 1, P_.ctx_);
        bool zero = fmpz_mpoly_is_zero(C.v, P_.ctx_);
        bool cst = !zero && fmpz_mpoly_is_fmpz(C.v, P_.ctx_);
        std::vector<int> fs;
        if (!zero && !cst) fs = P_.add_factors(C.v);
        PolyD& d = pd(p);  // the deque may have grown
        d.czero[j] = zero;
        d.cconst[j] = cst;
        d.cfac[j] = fs;
        d.cmp[j] = std::make_unique<MP>(C);
        d.cdone[j] = 1;
    }

    const std::vector<int>& disc(int p) {
        if (!pd(p).disc_done) {
            std::vector<int> fs;
            if (pd(p).deg >= 2) {
                MP D(P_.ctx_);
                detail::discriminant(D.v, P_.polys_[p].v, level(p) - 1, P_.ctx_);
                fs = P_.add_factors(D.v);
            }
            PolyD& d = pd(p);
            d.disc = fs;
            d.disc_done = true;
        }
        return pd(p).disc;
    }

    const std::vector<int>& res(int a, int b) {
        auto key = std::make_pair(std::min(a, b), std::max(a, b));
        auto it = res_.find(key);
        if (it != res_.end()) return it->second;
        MP R(P_.ctx_);
        MP A = P_.polys_[a], B = P_.polys_[b];
        detail::resultant(R.v, A.v, B.v, level(a) - 1, P_.ctx_);
        std::vector<int> fs = P_.add_factors(R.v);
        return res_[key] = fs;
    }

    // ---------------------------------------------------------------------------------------------- the sample

    void push(const Coord& c) {
        s_.push_back(c);
        int k = (int)s_.size();
        for (int j = k + 1; j <= n_ + 1; ++j) rc_[j].clear();
        for (int j = k; j <= n_ + 1; ++j) sc_[j].clear();
        ++st.samples;
        if (st.samples > kMaxSamples) throw Failed{"too many samples"};
    }

    void pop() {
        int k = (int)s_.size();
        s_.pop_back();
        for (int j = k + 1; j <= n_ + 1; ++j) rc_[j].clear();
        for (int j = k; j <= n_ + 1; ++j) sc_[j].clear();
    }

    bool rational_prefix(int m) const {
        for (int v = 0; v < m; ++v)
            if (!s_[v].rat) return false;
        return true;
    }

    const arb_struct* cball(int v, slong prec) {
        Coord& c = s_[v];
        if (c.prec < prec) {
            if (c.num) {
                // refine the isolating ball by isolating the roots again over the prefix
                if (refine_list(v + 1, c.opoly, prec)) {
                    arb_set(c.ball.v, roots(v + 1, c.opoly).r[c.oidx].ball.v);
                    c.prec = prec;
                    return c.ball.v;
                }
                ensure_exact(v);
            }
            if (c.rat) arb_set_fmpq(c.ball.v, c.q.v, prec);
            else qqbar_get_arb(c.ball.v, c.a.v, prec);
            c.prec = prec;
        }
        return c.ball.v;
    }

    // the exact value of a validated numeric coordinate (the root of its polynomial over the prefix)
    void ensure_exact(int v) {
        if (!s_[v].num) return;
        Qb e;
        qqbar_set(e.v, exact_roots(v + 1, s_[v].opoly).r[s_[v].oidx].val.v);
        Coord& c = s_[v];
        c.num = false;
        if (qqbar_is_rational(e.v)) {
            c.rat = true;
            qqbar_get_fmpq(c.q.v, e.v);
        } else {
            qqbar_set(c.a.v, e.v);
        }
    }

    void coef_q(fmpq_t out, const Coef& cf, int nv) {
        fmpq_zero(out);
        Fq t, pw;
        for (size_t i = 0; i < cf.c.size(); ++i) {
            fmpz_set(fmpq_numref(t.v), cf.c[i].v);
            fmpz_one(fmpq_denref(t.v));
            for (int v = 0; v < nv; ++v) {
                int e = cf.e[i * nv + v];
                if (!e) continue;
                fmpq_pow_si(pw.v, s_[v].q.v, e);
                fmpq_mul(t.v, t.v, pw.v);
            }
            fmpq_add(out, out, t.v);
        }
    }

    void coef_arb(arb_t out, const Coef& cf, int nv, slong prec) {
        arb_zero(out);
        Ab t, pw;
        for (size_t i = 0; i < cf.c.size(); ++i) {
            arb_set_round_fmpz(t.v, cf.c[i].v, prec);
            for (int v = 0; v < nv; ++v) {
                int e = cf.e[i * nv + v];
                if (!e) continue;
                arb_pow_ui(pw.v, cball(v, prec), (ulong)e, prec);
                arb_mul(t.v, t.v, pw.v, prec);
            }
            arb_add(out, out, t.v, prec);
        }
    }

    // sign of the projection polynomial q of level j at s_1..s_j
    int sign_at(int q) {
        int j = level(q);
        if ((int)s_.size() < j) throw UnsupportedDomainError("cad: internal error (sign above the sample)");
        auto it = sc_[j].find(q);
        if (it != sc_[j].end()) return it->second;
        PolyD& d = pd(q);
        int sg = 2;
        if (rational_prefix(j)) {
            Fq acc, c;
            const fmpq* x = s_[j - 1].q.v;
            for (int i = d.deg; i >= 0; --i) {
                fmpq_mul(acc.v, acc.v, x);
                if (!d.coef[i].c.empty()) {
                    coef_q(c.v, d.coef[i], j - 1);
                    fmpq_add(acc.v, acc.v, c.v);
                }
            }
            sg = fmpq_sgn(acc.v);
        } else {
            Ab acc, c;
            for (slong prec = kPrec0; prec <= 256 && sg == 2; prec *= 2) {
                const arb_struct* x = cball(j - 1, prec);
                arb_zero(acc.v);
                for (int i = d.deg; i >= 0; --i) {
                    arb_mul(acc.v, acc.v, x, prec);
                    if (!d.coef[i].c.empty()) {
                        coef_arb(c.v, d.coef[i], j - 1, prec);
                        arb_add(acc.v, acc.v, c.v, prec);
                    }
                }
                if (!arb_contains_zero(acc.v)) sg = arb_is_positive(acc.v) ? 1 : -1;
            }
            if (sg == 2) {
                // locate s_j among the roots of q over s_1..s_(j-1)
                RootList& rl = roots(j, q);
                if (rl.nullified) {
                    sg = 0;
                } else {
                    Val sv;
                    sv.c = &s_[j - 1];
                    int above = 0;
                    sg = 2;
                    for (int i = 0; i < (int)roots(j, q).r.size(); ++i) {
                        int c = cmp(j, Val{0, q, i}, sv);
                        if (c == 0) { sg = 0; break; }
                        if (c > 0) above += roots(j, q).r[i].mult;
                    }
                    if (sg != 0) sg = (above & 1) ? -roots(j, q).lc_sign : roots(j, q).lc_sign;
                }
            }
        }
        sc_[j][q] = sg;
        return sg;
    }

    // ---------------------------------------------------------------------------------------------- roots

    // real roots of an integer polynomial (factorisation, exact algebraic numbers, sorted)
    void roots_fmpz(const fmpz_poly_t P0, std::vector<Root>& out) {
        detail::univariate_budget(P0);
        fmpz_poly_factor_t fac;
        fmpz_poly_factor_init(fac);
        fmpz_poly_factor(fac, P0);
        Fz t;
        for (slong i = 0; i < fac->num; ++i) {
            fmpz_poly_struct* f = fac->p + i;
            fmpz_poly_content(t.v, f);
            if (!fmpz_is_one(t.v)) fmpz_poly_scalar_divexact_fmpz(f, f, t.v);
            if (fmpz_sgn(fmpz_poly_lead(f)) < 0) fmpz_poly_neg(f, f);
            slong d = fmpz_poly_degree(f);
            if (d == 1) {
                Fq r;
                fmpz_neg(fmpq_numref(r.v), f->coeffs + 0);
                fmpz_set(fmpq_denref(r.v), f->coeffs + 1);
                fmpq_canonicalise(r.v);
                out.emplace_back();
                qqbar_set_fmpq(out.back().val.v, r.v);
                arb_set_fmpq(out.back().ball.v, r.v, kPrec0);
                out.back().mult = (int)fac->exp[i];
                continue;
            }
            if (d == 2) {
                // an irreducible quadratic: real roots (-b +- sqrt(D)) / 2a when D > 0
                Fz D, t2;
                fmpz_mul(D.v, f->coeffs + 1, f->coeffs + 1);
                fmpz_mul(t2.v, f->coeffs + 2, f->coeffs + 0);
                fmpz_mul_2exp(t2.v, t2.v, 2);
                fmpz_sub(D.v, D.v, t2.v);
                if (fmpz_sgn(D.v) > 0) {
                    Ab sq, den, num;
                    arb_set_fmpz(sq.v, D.v);
                    arb_sqrt(sq.v, sq.v, kPrec0);
                    arb_set_fmpz(den.v, f->coeffs + 2);
                    arb_mul_2exp_si(den.v, den.v, 1);
                    for (int sgn : {-1, 1}) {
                        if (sgn < 0) arb_neg(num.v, sq.v);
                        else arb_set(num.v, sq.v);
                        arb_sub_fmpz(num.v, num.v, f->coeffs + 1, kPrec0);
                        arb_div(num.v, num.v, den.v, kPrec0);
                        out.emplace_back();
                        fmpz_poly_set(QQBAR_POLY(out.back().val.v), f);
                        acb_set_arb(QQBAR_ENCLOSURE(out.back().val.v), num.v);
                        arb_set(out.back().ball.v, num.v);
                        out.back().mult = (int)fac->exp[i];
                    }
                }
                continue;
            }
            // real roots only (an irreducible factor is squarefree): isolating real balls are valid qqbar
            // enclosures, as arb_fmpz_poly_complex_roots returns real roots with exact zero imaginary part
            try {
                detail::univariate_budget(f);
            } catch (...) {
                fmpz_poly_factor_clear(fac);
                throw;
            }
            arb_ptr R = _arb_vec_init(d);
            slong nr = arb_fmpz_poly_real_roots(R, f, 0, kPrec0);
            for (slong r = 0; r < nr; ++r) {
                out.emplace_back();
                fmpz_poly_set(QQBAR_POLY(out.back().val.v), f);
                acb_set_arb(QQBAR_ENCLOSURE(out.back().val.v), R + r);
                arb_set(out.back().ball.v, R + r);
                out.back().mult = (int)fac->exp[i];
            }
            _arb_vec_clear(R, d);
        }
        fmpz_poly_factor_clear(fac);
        sort_exact(out);
    }

    static void sort_exact(std::vector<Root>& r) {
        std::sort(r.begin(), r.end(), [](const Root& a, const Root& b) {
            if (!arb_overlaps(a.ball.v, b.ball.v)) return mid_less(a.ball.v, b.ball.v);
            return qqbar_cmp_re(a.val.v, b.val.v) < 0;
        });
        for (size_t i = 1; i < r.size(); ++i)
            for (slong prec = 128; arb_overlaps(r[i - 1].ball.v, r[i].ball.v); prec *= 2) {
                qqbar_get_arb(r[i - 1].ball.v, r[i - 1].val.v, prec);
                qqbar_get_arb(r[i].ball.v, r[i].val.v, prec);
                if (prec > (slong(1) << 20)) throw Failed{"cannot separate two roots"};
            }
    }

    // Real roots of p over the algebraic sample (true degree deg) from ball coefficients at precision prec: simple
    // roots by Newton inclusion, or a unique double root located by the first subresultant when the discriminant
    // vanishes there (A. Strzebonski, J. Symbolic Comput. 41, 2006). 1 proved, 0 more precision, -1 give up.
    int numeric_isolate(int k, int p, int deg, slong prec, int& sq, std::vector<Root>& out) {
        out.clear();
        std::vector<Ab> c(deg + 1);
        for (int j = 0; j <= deg; ++j) coef_arb(c[j].v, pd(p).coef[j], k - 1, prec);
        auto r = isolate_simple(c, prec);
        if (r) {
            for (auto& b : *r) {
                out.emplace_back();
                arb_set(out.back().ball.v, b.v);
            }
            return 1;
        }
        if (deg < 2) return 0;
        if (sq < 0 && deg == pd(p).deg) {
            sq = 1;  // the discriminant vanishes exactly when there is a multiple root (zeros recorded at point samples)
            for (int f : disc(p))
                if (sign_at(f) == 0) sq = 0;
        }
        if (sq != 0) return 0;
        std::vector<Ab> dc(deg);
        for (int j = 1; j <= deg; ++j) arb_mul_si(dc[j - 1].v, c[j].v, j, prec);
        Ab s1, s0, rr;
        subres1(c, dc, prec, s1, s0);
        if (arb_contains_zero(s1.v)) return -1;
        arb_div(rr.v, s0.v, s1.v, prec);
        arb_neg(rr.v, rr.v);
        std::vector<Ab> q;
        if (!deflate2(c, rr.v, prec, q)) return -1;
        auto qr = isolate_simple(q, prec);
        if (!qr) return 0;
        for (auto& b : *qr)
            if (arb_overlaps(b.v, rr.v)) return 0;
        for (auto& b : *qr) {
            out.emplace_back();
            arb_set(out.back().ball.v, b.v);
        }
        out.emplace_back();
        arb_set(out.back().ball.v, rr.v);
        out.back().mult = 2;
        std::sort(out.begin(), out.end(), [](const Root& x, const Root& y) { return mid_less(x.ball.v, y.ball.v); });
        return 1;
    }

    // p(s, y) over Q(alpha) when s_1..s_(k-1) has exactly one irrational coordinate alpha: its squarefree parts.
    std::shared_ptr<FieldParts> field_parts(int k, int p, int deg) {
        int irr = -1;
        for (int v = 0; v < k - 1; ++v) {
            ensure_exact(v);
            if (s_[v].rat) continue;
            if (irr >= 0) return nullptr;
            irr = v;
        }
        if (irr < 0) return nullptr;
        auto fp = std::make_shared<FieldParts>();
        fp->coord = irr;
        fp->K = std::make_unique<detail::F1>(QQBAR_POLY(s_[irr].a.v));
        const detail::F1& K = *fp->K;
        int nv = k - 1;
        detail::Pol<detail::F1> P;
        fmpq_poly_t q;
        fmpq_poly_init(q);
        Fq r, pw;
        for (int j = 0; j <= deg; ++j) {
            fmpq_poly_zero(q);
            const Coef& cf = pd(p).coef[j];
            for (size_t t = 0; t < cf.c.size(); ++t) {
                fmpz_set(fmpq_numref(r.v), cf.c[t].v);
                fmpz_one(fmpq_denref(r.v));
                int ea = 0;
                for (int v = 0; v < nv; ++v) {
                    int e = cf.e[t * nv + v];
                    if (!e) continue;
                    if (v == irr) { ea = e; continue; }
                    fmpq_pow_si(pw.v, s_[v].q.v, e);
                    fmpq_mul(r.v, r.v, pw.v);
                }
                fmpq_poly_t mono;
                fmpq_poly_init(mono);
                fmpq_poly_set_coeff_fmpq(mono, ea, r.v);
                fmpq_poly_add(q, q, mono);
                fmpq_poly_clear(mono);
            }
            P.push_back(K.from_poly(q));
        }
        fmpq_poly_clear(q);
        detail::ptrim(K, P);
        if (detail::pdeg<detail::F1>(P) < 1) return nullptr;
        fp->parts = detail::psquarefree(K, P);
        return fp;
    }

    // simple roots of each squarefree part (pairwise coprime: no common roots), with the part's multiplicity
    int field_isolate(const FieldParts& fp, slong prec, std::vector<Root>& out) {
        out.clear();
        const arb_struct* alpha = cball(fp.coord, prec);
        for (const auto& [g, m] : fp.parts) {
            std::vector<Ab> c(g.size());
            for (size_t j = 0; j < g.size(); ++j) fp.K->ball(c[j].v, g[j], alpha, prec);
            auto rr = isolate_simple(c, prec);
            if (!rr) return 0;
            for (auto& b : *rr) {
                out.emplace_back();
                arb_set(out.back().ball.v, b.v);
                out.back().mult = m;
            }
        }
        std::sort(out.begin(), out.end(), [](const Root& x, const Root& y) { return mid_less(x.ball.v, y.ball.v); });
        for (size_t i = 1; i < out.size(); ++i)
            if (arb_overlaps(out[i - 1].ball.v, out[i].ball.v)) return 0;
        return 1;
    }

    // the isolation a root list was computed with, at another precision
    int isolate_again(int k, int p, RootList& rl, slong prec, int& sq, std::vector<Root>& out) {
        if (rl.field) return field_isolate(*rl.field, prec, out);
        return numeric_isolate(k, p, rl.deg, prec, sq, out);
    }

    // The roots of the level-k polynomial p over s_1..s_(k-1).
    RootList& roots(int k, int p) {
        auto it = rc_[k].find(p);
        if (it != rc_[k].end()) return it->second;
        RootList rl;
        PolyD& d = pd(p);
        if ((int)s_.size() < k - 1) throw UnsupportedDomainError("cad: internal error (roots above the sample)");
        if (rational_prefix(k - 1)) {
            ++st.rational_roots;
            std::vector<Fq> cs(d.deg + 1);
            Fz L, t;
            fmpz_one(L.v);
            for (int j = 0; j <= d.deg; ++j) {
                if (d.coef[j].c.empty()) continue;
                coef_q(cs[j].v, d.coef[j], k - 1);
                fmpz_lcm(L.v, L.v, fmpq_denref(cs[j].v));
            }
            fmpz_poly_t P;
            fmpz_poly_init(P);
            for (int j = 0; j <= d.deg; ++j) {
                if (fmpq_is_zero(cs[j].v)) continue;
                fmpz_divexact(t.v, L.v, fmpq_denref(cs[j].v));
                fmpz_mul(t.v, t.v, fmpq_numref(cs[j].v));
                fmpz_poly_set_coeff_fmpz(P, j, t.v);
            }
            if (fmpz_poly_is_zero(P)) {
                rl.nullified = true;
            } else {
                rl.lc_sign = fmpz_sgn(fmpz_poly_lead(P));
                if (fmpz_poly_degree(P) >= 1) roots_fmpz(P, rl.r);
            }
            fmpz_poly_clear(P);
            rl.exact = true;
            return rc_[k][p] = std::move(rl);
        }
        // the true degree over the algebraic sample
        int deg = -1;
        for (int j = d.deg; j >= 0 && deg < 0; --j) {
            if (pd(p).coef[j].c.empty()) continue;
            Ab v;
            coef_arb(v.v, pd(p).coef[j], k - 1, 128);
            if (!arb_contains_zero(v.v)) {
                deg = j;
                rl.lc_sign = arb_is_positive(v.v) ? 1 : -1;
                break;
            }
            // exact: the coefficient is the product of its projection factors (signs at the sample)
            coef_info(p, j);
            if (pd(p).cconst[j]) {
                deg = j;
                rl.lc_sign = arb_is_positive(v.v) ? 1 : -1;
                break;
            }
            int sg = 1;
            for (int f : pd(p).cfac[j]) sg *= sign_at(f);
            if (sg != 0) {
                for (slong prec = 256;; prec *= 2) {
                    coef_arb(v.v, pd(p).coef[j], k - 1, prec);
                    if (!arb_contains_zero(v.v)) break;
                    if (prec > (slong(1) << 16)) throw Failed{"cannot decide the sign of a coefficient"};
                }
                deg = j;
                rl.lc_sign = arb_is_positive(v.v) ? 1 : -1;
            }
        }
        if (deg < 0) {
            rl.nullified = true;
            rl.exact = true;
            return rc_[k][p] = std::move(rl);
        }
        rl.deg = deg;
        if (deg >= 1) {
            int sq = -1;
            for (slong prec = kPrec0; prec <= kNumericMax; prec *= 2) {
                int r = numeric_isolate(k, p, deg, prec, sq, rl.r);
                if (r > 0) {
                    ++st.numeric_roots;
                    return rc_[k][p] = std::move(rl);
                }
                if (r < 0) break;
            }
            rl.r.clear();
            // multiple or clustered roots: exact squarefree decomposition over Q(alpha) when one coordinate is
            // irrational; towers of number fields (several irrational coordinates) are the CAD's job (lift.cpp)
            rl.field = field_parts(k, p, deg);
            if (rl.field) {
                for (slong prec = kPrec0; prec <= 4096; prec *= 2) {
                    if (field_isolate(*rl.field, prec, rl.r) > 0) {
                        ++st.field_roots;
                        return rc_[k][p] = std::move(rl);
                    }
                }
            }
            throw Failed{"roots over an algebraic sample need exact arithmetic"};
        }
        rl.exact = true;
        return rc_[k][p] = std::move(rl);
    }

    // The norm N(y) = Res_t1(m_1, ... Res_tm(m_m, p(t, y))) over the irrational coordinates: its real roots
    // contain every real root of p(s, y).
    void norm_candidates(int k, int p, std::vector<Root>& cand) {
        for (int v = 0; v < k - 1; ++v) ensure_exact(v);
        std::vector<int> irr;
        for (int v = 0; v < k - 1; ++v)
            if (!s_[v].rat) irr.push_back(v);
        int m = (int)irr.size();
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_ctx_init(ctx, m + 1, ORD_LEX);
        fmpz_mpoly_t P, M, R;
        fmpz_mpoly_init(P, ctx);
        fmpz_mpoly_init(M, ctx);
        fmpz_mpoly_init(R, ctx);
        PolyD& d = pd(p);
        int nv = k - 1;
        std::vector<std::pair<std::vector<ulong>, Fq>> terms;
        Fz L;
        fmpz_one(L.v);
        Fq r, pw;
        for (int j = 0; j <= d.deg; ++j) {
            const Coef& cf = d.coef[j];
            for (size_t t = 0; t < cf.c.size(); ++t) {
                std::vector<ulong> ex(m + 1, 0);
                ex[m] = (ulong)j;
                fmpz_set(fmpq_numref(r.v), cf.c[t].v);
                fmpz_one(fmpq_denref(r.v));
                for (int v = 0; v < nv; ++v) {
                    int x = cf.e[t * nv + v];
                    if (!x) continue;
                    auto pos = std::find(irr.begin(), irr.end(), v);
                    if (pos != irr.end()) { ex[pos - irr.begin()] = (ulong)x; continue; }
                    fmpq_pow_si(pw.v, s_[v].q.v, x);
                    fmpq_mul(r.v, r.v, pw.v);
                }
                terms.push_back({ex, r});
                fmpz_lcm(L.v, L.v, fmpq_denref(r.v));
            }
        }
        Fz c;
        for (auto& [ex, q] : terms) {
            fmpz_divexact(c.v, L.v, fmpq_denref(q.v));
            fmpz_mul(c.v, c.v, fmpq_numref(q.v));
            fmpz_mpoly_t T;
            fmpz_mpoly_init(T, ctx);
            fmpz_mpoly_set_coeff_fmpz_ui(T, c.v, ex.data(), ctx);
            fmpz_mpoly_add(P, P, T, ctx);
            fmpz_mpoly_clear(T, ctx);
        }
        bool ok = true;
        for (int i = m - 1; i >= 0 && ok; --i) {
            const fmpz_poly_struct* mi = QQBAR_POLY(s_[irr[i]].a.v);
            fmpz_mpoly_zero(M, ctx);
            for (slong e = 0; e <= fmpz_poly_degree(mi); ++e) {
                std::vector<ulong> ex(m + 1, 0);
                ex[i] = (ulong)e;
                fmpz_mpoly_set_coeff_fmpz_ui(M, mi->coeffs + e, ex.data(), ctx);
            }
            detail::resultant(R, M, P, i, ctx);
            ok = !fmpz_mpoly_is_zero(R, ctx);
            fmpz_mpoly_swap(P, R, ctx);
            check_deadline();
        }
        fmpz_poly_t N;
        fmpz_poly_init(N);
        if (ok) ok = fmpz_mpoly_get_fmpz_poly(N, P, m, ctx) && fmpz_poly_degree(N) >= 1;
        fmpz_mpoly_clear(P, ctx);
        fmpz_mpoly_clear(M, ctx);
        fmpz_mpoly_clear(R, ctx);
        fmpz_mpoly_ctx_clear(ctx);
        if (!ok) {
            fmpz_poly_clear(N);
            throw Failed{"norm vanishes"};
        }
        roots_fmpz(N, cand);
        fmpz_poly_clear(N);
    }

    RootList& exact_roots(int k, int p) {
        RootList& rl = roots(k, p);
        if (rl.exact) return rl;
        std::vector<Root> ex;
        ++st.upgrades;
        // the norm's real roots contain the roots; a numeric isolating ball that meets exactly one of them
        // identifies it (no exact evaluation needed)
        std::vector<Root> cand;
        norm_candidates(k, p, cand);
        int sq = -1;
        for (slong prec = kPrec0; prec <= (slong(1) << 14) && ex.empty(); prec *= 2) {
            std::vector<Root> iso;
            int r = isolate_again(k, p, rl, prec, sq, iso);
            if (r < 0) break;
            if (r == 0 || iso.size() != rl.r.size()) continue;
            std::vector<Root> got;
            bool ok = true;
            for (auto& rt : iso) {
                int hit = -1, cnt = 0;
                for (int i = 0; i < (int)cand.size(); ++i) {
                    Ab cb;
                    qqbar_get_arb(cb.v, cand[i].val.v, prec);
                    if (arb_overlaps(cb.v, rt.ball.v)) ++cnt, hit = i;
                }
                if (cnt != 1) { ok = false; break; }
                got.push_back(cand[hit]);
                got.back().mult = rt.mult;
                arb_set(got.back().ball.v, rt.ball.v);
            }
            if (ok) ex = std::move(got);
        }
        if (ex.empty() && !rl.r.empty()) throw Failed{"cannot identify the exact roots"};
        if (ex.size() != rl.r.size()) throw Failed{"numeric and exact roots differ"};
        for (size_t i = 0; i < ex.size(); ++i)
            if (ex[i].mult != rl.r[i].mult) throw Failed{"numeric and exact roots differ"};
        rl.r = std::move(ex);
        rl.exact = true;
        return rl;
    }

    // ---------------------------------------------------------------------------------------------- values

    void exact_of(int k, const Val& v, Qb& out) {
        if (v.c && v.c->num) {
            exact_of(k, Val{0, v.c->opoly, v.c->oidx}, out);
            return;
        }
        if (v.c) {
            if (v.c->rat) qqbar_set_fmpq(out.v, v.c->q.v);
            else qqbar_set(out.v, v.c->a.v);
            return;
        }
        qqbar_set(out.v, exact_roots(k, v.poly).r[v.idx].val.v);
    }

    void ball_of(int k, const Val& v, Ab& out, slong prec) {
        if (v.c && v.c->num) {
            ball_of(k, Val{0, v.c->opoly, v.c->oidx}, out, prec);
            return;
        }
        if (v.c) {
            if (v.c->rat) arb_set_fmpq(out.v, v.c->q.v, prec);
            else qqbar_get_arb(out.v, v.c->a.v, prec);
            return;
        }
        RootList& rl = roots(k, v.poly);
        if (prec > kPrec0 || !rl.exact) {
            if (prec <= kPrec0) {
                arb_set(out.v, rl.r[v.idx].ball.v);
                return;
            }
            if (refine_list(k, v.poly, prec)) {
                arb_set(out.v, roots(k, v.poly).r[v.idx].ball.v);
                return;
            }
            RootList& ex = exact_roots(k, v.poly);
            qqbar_get_arb(out.v, ex.r[v.idx].val.v, prec);
            return;
        }
        arb_set(out.v, rl.r[v.idx].ball.v);
    }

    // p(s, t) == 0 for a rational t, from the signs of the irreducible factors of p(x', t) at s (no qqbar).
    bool vanishes_at_rational(int k, int p, const fmpq_t t) {
        PolyD& d = pd(p);
        int nv = k - 1;
        {
            // a ball that excludes zero decides it at once
            Ab acc, c, tb;
            for (slong prec = kPrec0; prec <= 256; prec *= 2) {
                arb_set_fmpq(tb.v, t, prec);
                arb_zero(acc.v);
                for (int j = d.deg; j >= 0; --j) {
                    arb_mul(acc.v, acc.v, tb.v, prec);
                    if (!d.coef[j].c.empty()) {
                        coef_arb(c.v, d.coef[j], nv, prec);
                        arb_add(acc.v, acc.v, c.v, prec);
                    }
                }
                if (!arb_contains_zero(acc.v)) return false;
            }
        }
        MP g(P_.ctx_);
        Fz num, den, pw, cc;
        std::vector<ulong> ex(n_, 0);
        for (int j = 0; j <= d.deg; ++j) {
            // c_j(x') num^j den^(deg - j)
            fmpz_pow_ui(num.v, fmpq_numref(t), (ulong)j);
            fmpz_pow_ui(den.v, fmpq_denref(t), (ulong)(d.deg - j));
            fmpz_mul(pw.v, num.v, den.v);
            const Coef& cf = pd(p).coef[j];
            for (size_t i = 0; i < cf.c.size(); ++i) {
                std::fill(ex.begin(), ex.end(), 0);
                for (int v = 0; v < nv; ++v) ex[v] = (ulong)cf.e[i * nv + v];
                fmpz_mul(cc.v, cf.c[i].v, pw.v);
                MP term(P_.ctx_);
                fmpz_mpoly_set_coeff_fmpz_ui(term.v, cc.v, ex.data(), P_.ctx_);
                fmpz_mpoly_add(g.v, g.v, term.v, P_.ctx_);
            }
        }
        if (fmpz_mpoly_is_zero(g.v, P_.ctx_)) return true;
        if (fmpz_mpoly_is_fmpz(g.v, P_.ctx_)) return false;
        std::vector<int> fs = P_.add_factors(g.v);
        for (int f : fs)
            if (sign_at(f) == 0) return true;
        return false;
    }

    // Refine the numeric root list of p (same roots, smaller balls).
    bool refine_list(int k, int p, slong prec) {
        RootList& rl = roots(k, p);
        if (rl.exact) return true;
        int sq = -1;
        std::vector<Root> iso;
        if (isolate_again(k, p, rl, prec, sq, iso) <= 0 || iso.size() != rl.r.size()) return false;
        for (size_t i = 0; i < iso.size(); ++i) {
            if (iso[i].mult != rl.r[i].mult) return false;
            arb_set(rl.r[i].ball.v, iso[i].ball.v);
        }
        return true;
    }

    // Two roots of different polynomials over an algebraic sample without exact arithmetic (Strzebonski): when
    // res(p, q) does not vanish at the sample they differ and refined balls order them; when it vanishes and the
    // first subresultant has a nonzero leading coefficient there is exactly one common root, located by S_1.
    // 1 equal, -1 / +1 the order, 0 undecided.
    int numeric_cmp(int k, const Val& a, const Val& b) {
        int p = a.poly, q = b.poly;
        RootList& rp = roots(k, p);
        RootList& rq = roots(k, q);
        if (rp.deg != pd(p).deg || rq.deg != pd(q).deg) return 0;
        bool common = false;
        for (int f : res(p, q))
            if (sign_at(f) == 0) common = true;
        for (slong prec = 128; prec <= 2048; prec *= 2) {
            if (!refine_list(k, p, prec) || !refine_list(k, q, prec)) return 0;
            const arb_struct* x = roots(k, p).r[a.idx].ball.v;
            const arb_struct* y = roots(k, q).r[b.idx].ball.v;
            if (!arb_overlaps(x, y)) return mid_less(x, y) ? -1 : 1;
            if (!common) continue;
            std::vector<Ab> cp(rp.deg + 1), cq(rq.deg + 1);
            for (int j = 0; j <= rp.deg; ++j) coef_arb(cp[j].v, pd(p).coef[j], k - 1, prec);
            for (int j = 0; j <= rq.deg; ++j) coef_arb(cq[j].v, pd(q).coef[j], k - 1, prec);
            Ab s1, s0, rc;
            subres1(cp, cq, prec, s1, s0);
            if (arb_contains_zero(s1.v)) return 0;
            arb_div(rc.v, s0.v, s1.v, prec);
            arb_neg(rc.v, rc.v);
            int na = 0, nb = 0, ia = -1, ib = -1;
            for (int i = 0; i < (int)roots(k, p).r.size(); ++i)
                if (arb_overlaps(roots(k, p).r[i].ball.v, rc.v)) ++na, ia = i;
            for (int i = 0; i < (int)roots(k, q).r.size(); ++i)
                if (arb_overlaps(roots(k, q).r[i].ball.v, rc.v)) ++nb, ib = i;
            if (na == 0 || nb == 0) return 0;  // inconsistent: let the exact path decide
            if (na == 1 && nb == 1 && ia == a.idx && ib == b.idx) return 2;
        }
        return 0;
    }

    int cmp(int k, const Val& a0, const Val& b0) {
        if (a0.inf || b0.inf) return (a0.inf > b0.inf) - (a0.inf < b0.inf);
        // a point sample is the root it was taken from
        Val a = a0, b = b0;
        if (a.c && a.c->opoly >= 0) a = Val{0, a.c->opoly, a.c->oidx};
        if (b.c && b.c->opoly >= 0) b = Val{0, b.c->opoly, b.c->oidx};
        if (!a.c && !b.c && a.poly == b.poly && a.idx == b.idx) return 0;
        if (!a.c && !b.c && a.poly == b.poly) return a.idx < b.idx ? -1 : 1;
        Ab x, y;
        ball_of(k, a, x, kPrec0);
        ball_of(k, b, y, kPrec0);
        if (!arb_overlaps(x.v, y.v)) return mid_less(x.v, y.v) ? -1 : 1;
        if (!a.c && !b.c && !rational_prefix(k - 1) && (!roots(k, a.poly).exact || !roots(k, b.poly).exact)) {
            int r = numeric_cmp(k, a, b);
            if (r == 2) return 0;
            if (r != 0) return r;
        }
        if ((a.c != nullptr) != (b.c != nullptr) && !rational_prefix(k - 1)) {
            // a rational sample against a numeric root: refine the root while p(s, t) is provably nonzero
            const Val& rv = a.c ? b : a;
            const Coord* t = a.c ? a.c : b.c;
            if (t->rat && !roots(k, rv.poly).exact) {
                bool zero = vanishes_at_rational(k, rv.poly, t->q.v);
                for (slong prec = 128; prec <= 4096; prec *= 2) {
                    if (!refine_list(k, rv.poly, prec)) break;
                    Ab tb;
                    arb_set_fmpq(tb.v, t->q.v, prec);
                    const std::vector<Root>& rr = roots(k, rv.poly).r;
                    if (!arb_overlaps(rr[rv.idx].ball.v, tb.v)) {
                        int c = mid_less(rr[rv.idx].ball.v, tb.v) ? -1 : 1;
                        return a.c ? -c : c;
                    }
                    if (zero) {
                        int cnt = 0;
                        for (const Root& x : rr) cnt += arb_overlaps(x.ball.v, tb.v);
                        if (cnt == 1) return 0;  // t is a root and this is the only one near it
                    }
                }
            }
        }
        Qb p, q;
        exact_of(k, a, p);
        exact_of(k, b, q);
        if (qqbar_equal(p.v, q.v)) return 0;
        return qqbar_cmp_re(p.v, q.v) < 0 ? -1 : 1;
    }

    // a rational strictly between lo < hi (either may be infinite), the simplest one
    // a pseudo-random fraction in [20/97, 77/97] (generic samples avoid the special points where a projection
    // factor vanishes identically)
    void random_unit(fmpq_t u) {
        rng_ = rng_ * 6364136223846793005ULL + 1442695040888963407ULL;
        fmpq_set_si(u, 20 + (slong)((rng_ >> 33) % 58), 97);
    }

    void between(int k, const Val& lo, const Val& hi, fmpq_t out) {
        Fq a, b;
        if (lo.inf < 0 && hi.inf > 0) {
            if (generic_) {
                random_unit(out);
                fmpq_mul_2exp(out, out, 1);
                fmpq_sub_si(out, out, 1);
            } else {
                fmpq_zero(out);
            }
            return;
        }
        for (slong prec = kPrec0;; prec *= 2) {
            if (prec > (slong(1) << 20)) throw Failed{"cannot separate a sample"};
            Ab x, y;
            arf_t u;
            arf_init(u);
            if (lo.inf >= 0) {
                ball_of(k, lo, x, prec);
                arb_get_ubound_arf(u, x.v, ARF_PREC_EXACT);
                arf_get_fmpq(a.v, u);
            }
            if (hi.inf <= 0) {
                ball_of(k, hi, y, prec);
                arb_get_lbound_arf(u, y.v, ARF_PREC_EXACT);
                arf_get_fmpq(b.v, u);
            }
            arf_clear(u);
            if (generic_) {
                Fq r;
                random_unit(r.v);
                if (lo.inf < 0) {
                    fmpq_sub_si(out, b.v, 1);
                    fmpq_sub(out, out, r.v);
                    return;
                }
                if (hi.inf > 0) {
                    fmpq_add_si(out, a.v, 1);
                    fmpq_add(out, out, r.v);
                    return;
                }
                if (fmpq_cmp(a.v, b.v) >= 0) continue;
                fmpq_sub(out, b.v, a.v);
                fmpq_mul(out, out, r.v);
                fmpq_add(out, out, a.v);
                return;
            }
            if (lo.inf < 0) {
                if (fmpq_sgn(b.v) > 0) {
                    fmpq_zero(out);
                } else {
                    Fz z;
                    fmpz_cdiv_q(z.v, fmpq_numref(b.v), fmpq_denref(b.v));
                    fmpz_sub_ui(z.v, z.v, 1);
                    fmpz_set(fmpq_numref(out), z.v);
                    fmpz_one(fmpq_denref(out));
                }
                return;
            }
            if (hi.inf > 0) {
                if (fmpq_sgn(a.v) < 0) {
                    fmpq_zero(out);
                } else {
                    Fz z;
                    fmpz_fdiv_q(z.v, fmpq_numref(a.v), fmpq_denref(a.v));
                    fmpz_add_ui(z.v, z.v, 1);
                    fmpz_set(fmpq_numref(out), z.v);
                    fmpz_one(fmpq_denref(out));
                }
                return;
            }
            if (fmpq_cmp(a.v, b.v) >= 0) continue;
            fmpq_simplest_between(out, a.v, b.v);
            if (fmpq_equal(out, a.v) || fmpq_equal(out, b.v)) {
                Fq w, a2, b2;
                fmpq_sub(w.v, b.v, a.v);
                fmpq_div_2exp(w.v, w.v, 6);
                fmpq_add(a2.v, a.v, w.v);
                fmpq_sub(b2.v, b.v, w.v);
                fmpq_simplest_between(out, a2.v, b2.v);
            }
            return;
        }
    }

    Coord coord_of(int k, const Val& v, bool exact = false) {
        Coord c;
        if (!exact && !v.c && !roots(k, v.poly).exact) {
            c.rat = false;
            c.num = true;
            c.opoly = v.poly;
            c.oidx = v.idx;
            return c;
        }
        Qb e;
        exact_of(k, v, e);
        if (!v.c) {
            c.opoly = v.poly;
            c.oidx = v.idx;
        }
        if (qqbar_is_rational(e.v)) {
            c.rat = true;
            qqbar_get_fmpq(c.q.v, e.v);
        } else {
            c.rat = false;
            qqbar_set(c.a.v, e.v);
        }
        return c;
    }

    // ---------------------------------------------------------------------------------------------- root groups

    struct Ent {
        int poly, idx;
    };
    struct Groups {
        std::vector<std::vector<Ent>> g;            // equal roots, ascending
        std::map<int, std::vector<std::pair<int, int>>> of;  // poly -> (group, multiplicity) of its roots
    };

    Groups group(int k, const std::vector<int>& polys) {
        std::vector<Ent> es;
        for (int p : polys) {
            RootList& rl = roots(k, p);
            for (int i = 0; i < (int)rl.r.size(); ++i) es.push_back({p, i});
        }
        std::sort(es.begin(), es.end(), [&](const Ent& a, const Ent& b) {
            return cmp(k, Val{0, a.poly, a.idx}, Val{0, b.poly, b.idx}) < 0;
        });
        Groups G;
        for (size_t i = 0; i < es.size(); ++i) {
            if (i == 0 || cmp(k, Val{0, es[i - 1].poly, es[i - 1].idx}, Val{0, es[i].poly, es[i].idx}) != 0)
                G.g.emplace_back();
            G.g.back().push_back(es[i]);
        }
        for (int gi = 0; gi < (int)G.g.size(); ++gi)
            for (const Ent& e : G.g[gi]) G.of[e.poly].push_back({gi, roots(k, e.poly).r[e.idx].mult});
        return G;
    }

    // sign of the level-k polynomial q on region r (even: sector below group r/2, odd: group (r-1)/2)
    int region_sign(int k, const Groups& G, int q, int r) {
        RootList& rl = roots(k, q);
        if (rl.nullified) return 0;
        int above = 0;
        auto it = G.of.find(q);
        if (it != G.of.end()) {
            for (auto [gi, m] : it->second) {
                if (r % 2 == 1 && gi == (r - 1) / 2) return 0;
                if (2 * gi + 1 > r) above += m;
            }
        }
        return (above & 1) ? -rl.lc_sign : rl.lc_sign;
    }

    // ---------------------------------------------------------------------------------------------- formula

    static bool op_holds(int op, int s) {
        switch (op) {
            case 0: return s < 0;
            case 1: return s <= 0;
            case 2: return s > 0;
            case 3: return s >= 0;
            case 4: return s == 0;
            default: return s != 0;
        }
    }

    // three-valued truth at level k (1, 0, -1 unknown); cons gets the polynomials whose signs decided it
    template <class SignK>
    int ev(int t, int k, SignK& signk, std::vector<int>& cons) {
        const TreeInput& T = tree_[t];
        if (T.type == 3) return T.args.at(0) != 0;
        if (T.type == 2) {
            const AtomInput& a = atoms_[T.args[0]];
            int s = a.sign;
            if (s == 0) return op_holds(a.op, 0);
            bool unknown = false;
            std::vector<int> used;
            for (auto [f, e] : a.factors) {
                int lev = level(f);
                if (lev > k) {
                    unknown = true;
                    continue;
                }
                int sg = lev == k ? signk(f) : sign_at(f);
                if (sg == 0) {
                    cons.push_back(f);
                    return op_holds(a.op, 0);
                }
                used.push_back(f);
                if ((e & 1) && sg < 0) s = -s;
            }
            if (unknown) return -1;
            cons.insert(cons.end(), used.begin(), used.end());
            return op_holds(a.op, s);
        }
        int decisive = T.type == 0 ? 0 : 1;
        bool unk = false;
        std::vector<int> acc;
        for (int c : T.args) {
            std::vector<int> cc;
            int v = ev(c, k, signk, cc);
            if (v == decisive) {
                cons.insert(cons.end(), cc.begin(), cc.end());
                return v;
            }
            if (v < 0) unk = true;
            else acc.insert(acc.end(), cc.begin(), cc.end());
        }
        if (unk) return -1;
        cons.insert(cons.end(), acc.begin(), acc.end());
        return 1 - decisive;
    }

    static void uniq(std::vector<int>& v) {
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
    }

    // decided regions of level k over the sample, generalised to the largest intervals bounded by roots of the
    // polynomials each value depended on
    std::vector<Itv> initial(int k) {
        const std::vector<int>& P = lev_polys_[k];
        Groups G = group(k, P);
        int ng = (int)G.g.size();
        std::vector<Itv> out;
        std::set<std::tuple<int, int, int, int>> seen;
        // sectors first (rational samples for witnesses)
        std::vector<int> order;
        for (int r = 0; r <= 2 * ng; r += 2) order.push_back(r);
        for (int r = 1; r <= 2 * ng; r += 2) order.push_back(r);
        for (int r : order) {
            std::vector<int> cons;
            auto signk = [&](int q) { return region_sign(k, G, q, r); };
            int v = tree_.empty() ? 1 : ev((int)tree_.size() - 1, k, signk, cons);
            if (v < 0) continue;
            uniq(cons);
            Itv I;
            I.truth = v;
            for (int q : cons) (level(q) == k ? I.main : I.down).push_back(q);
            auto has_main = [&](int gi, std::vector<int>* who) {
                bool any = false;
                for (const Ent& e : G.g[gi])
                    if (std::binary_search(I.main.begin(), I.main.end(), e.poly)) {
                        any = true;
                        if (who) who->push_back(e.poly);
                    }
                return any;
            };
            auto rep = [&](int gi) {
                for (const Ent& e : G.g[gi])
                    if (std::binary_search(I.main.begin(), I.main.end(), e.poly)) return Val{0, e.poly, e.idx};
                return Val{0, G.g[gi][0].poly, G.g[gi][0].idx};
            };
            int lo_g = -1, hi_g = ng;
            if (r % 2 == 1 && has_main((r - 1) / 2, nullptr)) {
                int gi = (r - 1) / 2;
                I.point = true;
                lo_g = hi_g = gi;
                has_main(gi, &I.L);
                I.U = I.L;
                I.lo = I.hi = rep(gi);
            } else {
                int below = r % 2 == 1 ? (r - 1) / 2 - 1 : r / 2 - 1;
                int above = r % 2 == 1 ? (r - 1) / 2 + 1 : r / 2;
                for (int gi = below; gi >= 0; --gi)
                    if (has_main(gi, &I.L)) { lo_g = gi; break; }
                for (int gi = above; gi < ng; ++gi)
                    if (has_main(gi, &I.U)) { hi_g = gi; break; }
                I.lo = lo_g < 0 ? Val{-1} : rep(lo_g);
                I.hi = hi_g >= ng ? Val{1} : rep(hi_g);
            }
            uniq(I.L);
            uniq(I.U);
            if (!seen.insert({lo_g, hi_g, I.point ? 1 : 0, v}).second) continue;
            out.push_back(std::move(I));
            ++st.intervals;
        }
        return out;
    }

    // ---------------------------------------------------------------------------------------------- coverings

    struct Gap {
        bool point = false;
        Val p, lo, hi;
    };

    // The ordered minimal covering of R by the intervals (true) or the first gap (false).
    bool cover(int k, const std::vector<Itv>& iv, std::vector<int>& chosen, Gap& gap) {
        Val b{-1};
        bool closed = false;
        chosen.clear();
        while (b.inf <= 0) {
            int best = -1;
            Val bv;
            bool bc = false;
            for (int i = 0; i < (int)iv.size(); ++i) {
                const Itv& I = iv[i];
                Val reach;
                bool rc;
                if (I.point) {
                    if (closed || b.inf < 0 || cmp(k, I.lo, b) != 0) continue;
                    reach = I.lo;
                    rc = true;
                } else {
                    int c = I.lo.inf < 0 ? (b.inf < 0 ? 0 : -1) : (b.inf < 0 ? 1 : cmp(k, I.lo, b));
                    bool ok = c < 0 || (c == 0 && (closed || b.inf < 0));
                    if (!ok) continue;
                    reach = I.hi;
                    rc = false;
                    if (b.inf == 0) {
                        int h = cmp(k, reach, b);
                        if (h < 0 || (h == 0 && (closed || !rc))) continue;
                    }
                }
                if (best < 0) {
                    best = i, bv = reach, bc = rc;
                    continue;
                }
                int h = cmp(k, reach, bv);
                if (h > 0 || (h == 0 && rc && !bc)) best = i, bv = reach, bc = rc;
            }
            if (best < 0) {
                // the gap starts at b (b itself uncovered unless closed)
                gap = Gap();
                if (!closed && b.inf == 0) {
                    for (const Itv& I : iv)
                        if (!I.point && I.lo.inf == 0 && cmp(k, I.lo, b) == 0) {
                            gap.point = true;
                            gap.p = b;
                            return false;
                        }
                }
                Val nxt{1};
                for (const Itv& I : iv) {
                    if (I.lo.inf < 0) continue;
                    if (b.inf == 0 && cmp(k, I.lo, b) <= 0) continue;
                    if (nxt.inf > 0 || cmp(k, I.lo, nxt) < 0) nxt = I.lo;
                }
                gap.lo = b;
                gap.hi = nxt;
                return false;
            }
            chosen.push_back(best);
            b = bv;
            closed = bc;
        }
        return true;
    }

    // ---------------------------------------------------------------------------------------------- generalisation

    bool coef_nonzero(int p, int j) {
        coef_info(p, j);
        if (pd(p).cconst[j]) return true;
        if (pd(p).czero[j]) return false;
        for (int f : pd(p).cfac[j])
            if (sign_at(f) == 0) return false;
        return true;
    }

    // polynomials of level < k whose sign-invariance keeps the intervals (level k) valid around the sample
    // The polynomials (with "order needed" flags) whose invariance keeps the intervals valid around the sample. A
    // polynomial whose sign is all that matters (an atom, or a coefficient of a vanishing atom) that vanishes
    // identically over the sample stays zero on the cell where all its coefficients vanish; a projection factor would
    // also need an invariant order (McCallum), which fails there: the caller then uses the complete Lazard CAD.
    std::map<int, bool> characterize(int k, const std::vector<Itv>& iv, bool single) {
        ++st.characterizations;
        std::map<int, bool> R;
        auto add = [&](const std::vector<int>& fs, bool ord = true) {
            for (int f : fs) R[f] = R[f] || ord;
        };
        for (const Itv& I : iv) {
            for (int q : I.down) R[q] = R[q] || std::binary_search(I.ord.begin(), I.ord.end(), q);
            for (int p : I.main) {
                RootList& rl = roots(k, p);
                if (rl.nullified) {
                    if (std::binary_search(I.ord.begin(), I.ord.end(), p))
                        throw Failed{"a projection factor vanishes identically over a sample (" + pstr(p) + ")"};
                    for (int j = 0; j <= pd(p).deg; ++j) {
                        coef_info(p, j);
                        std::vector<int> fs = pd(p).cfac[j];
                        add(fs, false);
                    }
                    continue;
                }
                add(disc(p));
                for (int j = pd(p).deg; j >= 0; --j) {
                    coef_info(p, j);
                    if (pd(p).czero[j]) continue;
                    if (pd(p).cconst[j]) break;
                    // McCallum's theorem needs p degree-invariant: a sign condition on the coefficients
                    std::vector<int> fs = pd(p).cfac[j];
                    add(fs, false);
                    if (coef_nonzero(p, j)) break;
                }
                int nr = (int)roots(k, p).r.size();
                if (nr > 0) {
                    if (I.lo.inf == 0 && cmp(k, Val{0, p, 0}, I.lo) <= 0)
                        for (int q : I.L)
                            if (q != p) add(res(p, q));
                    if (I.hi.inf == 0 && cmp(k, Val{0, p, nr - 1}, I.hi) >= 0)
                        for (int q : I.U)
                            if (q != p) add(res(p, q));
                }
            }
            if (single && !I.point)
                for (int p : I.L)
                    for (int q : I.U)
                        if (p != q) add(res(p, q));
        }
        if (!single)
            for (size_t j = 0; j + 1 < iv.size(); ++j)
                for (int p : iv[j].U)
                    for (int q : iv[j + 1].L)
                        if (p != q) add(res(p, q));
        return R;
    }

    // the interval around the sample t of level k on which the characterisation R keeps its signs
    Itv interval_from(int k, const Coord& t, const std::map<int, bool>& R) {
        Itv J;
        for (auto [p, ord] : R) {
            int l = level(p);
            if (l == k) J.main.push_back(p);
            else if (l < k) J.down.push_back(p);
            else throw UnsupportedDomainError("cad: internal error (characterisation above the level)");
            if (ord) J.ord.push_back(p);
        }
        Val tv;
        tv.c = &t;
        Val lo{-1}, hi{1};
        std::vector<int> eq;
        for (int p : J.main) {
            RootList& rl = roots(k, p);
            for (int i = 0; i < (int)rl.r.size(); ++i) {
                Val v{0, p, i};
                int c = cmp(k, v, tv);
                if (c == 0) {
                    eq.push_back(p);
                    lo = hi = v;
                } else if (c < 0) {
                    if (eq.empty() && (lo.inf < 0 || cmp(k, v, lo) > 0)) lo = v;
                } else if (eq.empty() && (hi.inf > 0 || cmp(k, v, hi) < 0)) {
                    hi = v;
                }
            }
        }
        if (!eq.empty()) {
            J.point = true;
            J.lo = J.hi = lo;
            J.L = J.U = eq;
        } else {
            J.lo = lo;
            J.hi = hi;
            for (int p : J.main) {
                RootList& rl = roots(k, p);
                for (int i = 0; i < (int)rl.r.size(); ++i) {
                    Val v{0, p, i};
                    if (lo.inf == 0 && cmp(k, v, lo) == 0) J.L.push_back(p);
                    if (hi.inf == 0 && cmp(k, v, hi) == 0) J.U.push_back(p);
                }
            }
        }
        uniq(J.L);
        uniq(J.U);
        // a value of the interval that refers to a sample coordinate would dangle: re-anchor on a root
        if (J.point && J.lo.c) throw UnsupportedDomainError("cad: internal error (point interval without a root)");
        ++st.intervals;
        return J;
    }

    // ---------------------------------------------------------------------------------------------- the search

    void record_witness(int k, const Itv& J) {
        if (!wit_) return;
        Coord t;
        if (J.point) {
            t = coord_of(k, J.lo, true);
        } else {
            between(k, J.lo, J.hi, t.q.v);
            t.rat = true;
        }
        wit_->clear();
        for (int v = 0; v < k - 1; ++v) ensure_exact(v);
        for (int v = 0; v < k - 1; ++v) {
            wit_->emplace_back();
            wit_->back().rational = s_[v].rat;
            wit_->back().q = s_[v].q;
            wit_->back().a = s_[v].a;
        }
        wit_->emplace_back();
        wit_->back().rational = t.rat;
        wit_->back().q = t.q;
        wit_->back().a = t.a;
        // decided for every value of the remaining variables
        while ((int)wit_->size() < n_) wit_->emplace_back();
    }

    LRes level(int k, bool need) {
        check_deadline();
        int win = quant_[k - 1] == 2 ? 0 : 1;
        std::vector<Itv> I = initial(k);
        for (Itv& J : I)
            if (J.truth == win) {
                if (win == 1) record_witness(k, J);
                LRes r;
                r.truth = win;
                if (need) r.iv.push_back(J);
                return r;
            }
        std::vector<int> chosen;
        Gap gap;
        while (!cover(k, I, chosen, gap)) {
            if (k == n_) throw UnsupportedDomainError("cad: internal error (undecided region at the last level)");
            Coord t;
            std::vector<int> zeros;  // polynomials known to vanish at a point sample
            if (gap.point) {
                t = coord_of(k, gap.p);
                zeros.push_back(gap.p.poly);
                for (const Itv& J : I) {
                    if (J.lo.inf == 0 && cmp(k, J.lo, gap.p) == 0) zeros.insert(zeros.end(), J.L.begin(), J.L.end());
                    if (J.hi.inf == 0 && cmp(k, J.hi, gap.p) == 0) zeros.insert(zeros.end(), J.U.begin(), J.U.end());
                }
            } else {
                between(k, gap.lo, gap.hi, t.q.v);
                t.rat = true;
            }
            int win_c = quant_[k] == 2 ? 0 : 1;
            push(t);
            for (int z : zeros) sc_[k][z] = 0;
            LRes c = level(k + 1, win_c != win || need);
            bool use = c.truth != win || need;
            std::map<int, bool> R;
            if (use) R = characterize(k + 1, c.iv, c.truth == win_c);
            pop();
            if (c.truth == win) {
                LRes r;
                r.truth = win;
                if (need) {
                    r.iv.push_back(interval_from(k, t, R));
                    r.iv.back().truth = win;
                }
                return r;
            }
            Itv J = interval_from(k, t, R);
            J.truth = c.truth;
            I.push_back(std::move(J));
        }
        LRes r;
        r.truth = 1 - win;
        for (int i : chosen) r.iv.push_back(I[i]);
        return r;
    }

};

}  // namespace

int cover_decide(int n, const std::vector<Terms>& atoms, const std::vector<std::pair<int, int>>& specs,
                 const std::vector<TreeInput>& tree, const std::vector<int>& quant, std::vector<CoverCoord>* witness,
                 CoverStats* stats) {
    if (n < 1) throw UnsupportedDomainError("cad: no variables");
    // simplest samples first; when a projection factor vanishes identically over one of them, once more with
    // generic samples (such vanishing happens on a proper subvariety, typically at 0 or other simple values)
    std::string why;
    for (int attempt = 0; attempt < 2; ++attempt) {
        Cover c(n, atoms, specs, tree, quant);
        try {
            int r = c.run(witness, attempt == 1);
            if (stats) *stats = c.st;
            return r;
        } catch (const Failed& f) {
            if (stats) *stats = c.st;
            why = f.why;
        }
    }
    throw CoverFailed(why.c_str());
}

}  // namespace wolfsymb::cad
