// Lifting phase of CAD with validated numerics (see lift.hpp).
#include "cad/lift.hpp"

#include <flint/acb.h>
#include <flint/acb_poly.h>
#include <flint/arb_fmpz_poly.h>
#include <flint/arb_mat.h>
#include <flint/arf.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/nf.h>
#include <flint/nf_elem.h>

#include <algorithm>
#include <memory>
#include <numeric>
#include <type_traits>

#include "cad/field.hpp"
#include "cad/mpoly.hpp"
#include "core/deadline.hpp"

namespace wolfsymb::cad {

namespace {

constexpr slong kPrec0 = 64;
constexpr slong kMaxPrec = slong(1) << 15;
constexpr int kMaxNodes = 500000;
// A fact that the projection does not decide (a possible multiple or common root without the matching projection
// factor) is given up on beyond this precision and the stack is computed exactly.
constexpr slong kUnknownPrec = 512;

bool mid_less(const arb_t a, const arb_t b) { return arf_cmp(arb_midref(a), arb_midref(b)) < 0; }

// Real roots of sum c[i] x^i (ball coefficients, c[d] provably nonzero) when every root of every polynomial in the
// ball family is proved simple and isolated: n disjoint Newton inclusion discs (acb_poly_find_roots), a root is real
// when its disc meets the real axis and the conjugate disc meets no other disc (the conjugate root is then the root
// itself), non-real when the disc misses the axis. Sorted; nullopt when not proved at this precision.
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

void lower_q(fmpq_t out, const arb_t x) {
    arf_t u;
    arf_init(u);
    arb_get_lbound_arf(u, x, ARF_PREC_EXACT);
    arf_get_fmpq(out, u);
    arf_clear(u);
}

void upper_q(fmpq_t out, const arb_t x) {
    arf_t u;
    arf_init(u);
    arb_get_ubound_arf(u, x, ARF_PREC_EXACT);
    arf_get_fmpq(out, u);
    arf_clear(u);
}

}  // namespace

// ------------------------------------------------------------------------------------------------ setup

Engine::Engine(int n, const std::vector<PolyInput>& polys, const std::vector<std::tuple<int, int, std::vector<int>>>& res,
               const std::vector<AtomInput>& atoms, const std::vector<TreeInput>& tree, const std::vector<int>& quant)
    : n_(n), atoms_(atoms), tree_(tree), quant_(quant) {
    by_level_.assign(n + 2, {});
    polys_.resize(polys.size());
    for (size_t i = 0; i < polys.size(); ++i) {
        const PolyInput& in = polys[i];
        Poly& p = polys_[i];
        p.level = in.level;
        if (p.level < 1 || p.level > n) throw UnsupportedDomainError("cad: polynomial level out of range");
        p.deg = (int)in.coef.size() - 1;
        p.coef.resize(in.coef.size());
        int nv = p.level - 1;
        for (size_t j = 0; j < in.coef.size(); ++j) {
            for (const auto& [e, c] : in.coef[j]) {
                if ((int)e.size() != nv) throw UnsupportedDomainError("cad: bad exponent vector");
                p.coef[j].e.insert(p.coef[j].e.end(), e.begin(), e.end());
                p.coef[j].c.emplace_back();
                if (fmpz_set_str(p.coef[j].c.back().v, c.c_str(), 10) != 0)
                    throw UnsupportedDomainError("cad: invalid integer coefficient");
            }
        }
        p.czk.assign(in.coef.size(), 0);
        p.cz.assign(in.coef.size(), {});
        for (size_t j = 0; j < in.cz.size() && j < in.coef.size(); ++j)
            if (in.cz[j]) { p.czk[j] = 1; p.cz[j] = *in.cz[j]; }
        if (in.disc) { p.disck = true; p.disc = *in.disc; }
        p.lifted = in.lifted;
        by_level_[p.level].push_back((int)i);
    }
    for (const auto& [a, b, f] : res) res_[{std::min(a, b), std::max(a, b)}] = f;
    words_ = std::max<int>(1, ((int)polys_.size() + 63) / 64);
    nodes_.emplace_back();
    nodes_.back().zeros.assign(words_, 0);
    nodes_.back().prec = WORD_MAX;
}

bool Engine::is_zero_at(const Node& nd, int poly) const {
    size_t w = (size_t)poly >> 6;
    return w < nd.zeros.size() && ((nd.zeros[w] >> (poly & 63)) & 1);
}

bool Engine::any_zero(const Node& nd, const std::vector<int>& fs) const {
    for (int f : fs)
        if (is_zero_at(nd, f)) return true;
    return false;
}

void Engine::set_zero(Node& nd, int poly) {
    size_t w = (size_t)poly >> 6;
    if (w >= nd.zeros.size()) nd.zeros.resize(w + 1, 0);
    nd.zeros[w] |= uint64_t(1) << (poly & 63);
}

std::vector<int> Engine::path(int id) const {
    std::vector<int> p(nodes_[id].level);
    for (int a = id; nodes_[a].level > 0; a = nodes_[a].parent) p[nodes_[a].level - 1] = a;
    return p;
}

int Engine::coef_state(const Poly& p, int j, const Node& nd) const {
    if (p.coef[j].c.empty()) return 1;
    if (p.czk[j]) return any_zero(nd, p.cz[j]) ? 1 : 0;
    return -1;
}

// ------------------------------------------------------------------------------------------------ evaluation

void Engine::eval_coef_q(fmpq_t out, const Coef& cf, const std::vector<int>& pth, int nv) {
    fmpq_zero(out);
    fmpq_t t, pw;
    fmpq_init(t);
    fmpq_init(pw);
    for (size_t i = 0; i < cf.c.size(); ++i) {
        fmpz_set(fmpq_numref(t), cf.c[i].v);
        fmpz_one(fmpq_denref(t));
        for (int v = 0; v < nv; ++v) {
            int e = cf.e[i * nv + v];
            if (!e) continue;
            fmpq_pow_si(pw, nodes_[pth[v]].q.v, e);
            fmpq_mul(t, t, pw);
        }
        fmpq_add(out, out, t);
    }
    fmpq_clear(t);
    fmpq_clear(pw);
}

void Engine::eval_coef_arb(arb_t out, const Coef& cf, const std::vector<int>& pth, int nv, slong prec) {
    arb_zero(out);
    arb_t t, pw;
    arb_init(t);
    arb_init(pw);
    for (size_t i = 0; i < cf.c.size(); ++i) {
        arb_set_round_fmpz(t, cf.c[i].v, prec);
        for (int v = 0; v < nv; ++v) {
            int e = cf.e[i * nv + v];
            if (!e) continue;
            arb_pow_ui(pw, nodes_[pth[v]].ball.v, (ulong)e, prec);
            arb_mul(t, t, pw, prec);
        }
        arb_add(out, out, t, prec);
    }
    arb_clear(t);
    arb_clear(pw);
}

void Engine::ensure_prec(int id, slong prec) {
    for (int a : path(id)) coord_ball(a, prec);
}

void Engine::coord_ball(int id, slong prec) {
    Node& nd = nodes_[id];
    if (nd.prec >= prec) return;
    if (nd.ck == RAT) {
        arb_set_fmpq(nd.ball.v, nd.q.v, prec);
        nd.prec = prec;
    } else if (nd.ck == EXACT) {
        qqbar_get_arb(nd.ball.v, nd.a.v, prec);
        nd.prec = prec;
    } else {
        refine_stack(nd.parent, prec);
    }
}

// ------------------------------------------------------------------------------------------------ stacks

std::vector<int> Engine::stack_polys(int id, bool& full) {
    int k = nodes_[id].level + 1;
    auto nullified_here = [&](int p) {
        const Poly& P = polys_[p];
        for (int j = 0; j <= P.deg; ++j)
            if (coef_state(P, j, nodes_[id]) != 1) return false;
        return true;
    };
    std::vector<int> ps;
    bool unlifted = false, nullified = false;
    for (int p : by_level_[k]) {
        if (!polys_[p].lifted) { unlifted = true; continue; }
        ps.push_back(p);
        if (nullified_here(p)) nullified = true;
    }
    full = !unlifted;
    if (unlifted && (nullified || nodes_[id].force_full)) {
        // the equational constraint vanishes identically: over a point every polynomial is lifted (Davenport, Nair,
        // Sankaran and Uncu, "Lazard-style CAD and equational constraints", ISSAC 2023, Thm 4.6); over a cell of
        // positive dimension (a curtain) the reduced projection is not complete
        if (nodes_[id].dim > 0) throw NotWellOriented(ps.empty() ? -1 : ps[0]);
        nodes_[id].force_full = true;
        ps = by_level_[k];
        full = true;
    }
    if (k < n_) {
        // below the last level a nullified polynomial is replaced by its Lazard residue (the sections it delineates
        // keep the cells Lazard invariant, which the next projection needs); at the last level it is just zero
        std::vector<int> nul;
        for (int p : ps)
            if (nullified_here(p)) nul.push_back(p);
        for (int p : nul) lazard_residue(id, p);
    }
    for (auto [p, g] : nodes_[id].subst)
        std::replace(ps.begin(), ps.end(), p, g);
    return ps;
}

int Engine::lazard_residue(int id, int p) {
    for (auto [q, g] : nodes_[id].subst)
        if (q == p) return g;
    if (!lazard) throw UnsupportedDomainError("cad: a polynomial vanishes identically and no Lazard evaluation is set");
    auto terms = lazard(id, p);
    int k = polys_[p].level;
    std::string key = std::to_string(k);
    for (const auto& [e, c] : terms) {
        key += ';';
        for (int x : e) key += std::to_string(x) + ',';
        key += c;
    }
    int g;
    auto it = residues_.find(key);
    if (it != residues_.end()) {
        g = it->second;
    } else {
        Poly P;
        P.level = k;
        int d = 0;
        for (const auto& [e, c] : terms) {
            if ((int)e.size() < k) throw UnsupportedDomainError("cad: bad Lazard residue");
            d = std::max(d, e[k - 1]);
        }
        P.deg = d;
        P.coef.resize(d + 1);
        for (const auto& [e, c] : terms) {
            Coef& cf = P.coef[e[k - 1]];
            cf.e.insert(cf.e.end(), e.begin(), e.begin() + (k - 1));
            cf.c.emplace_back();
            if (fmpz_set_str(cf.c.back().v, c.c_str(), 10) != 0)
                throw UnsupportedDomainError("cad: invalid integer coefficient");
        }
        P.czk.assign(d + 1, 0);
        P.cz.assign(d + 1, {});
        polys_.push_back(std::move(P));
        g = (int)polys_.size() - 1;
        residues_[key] = g;
        ++stat_lazard;
    }
    nodes_[id].subst.push_back({p, g});
    return g;
}

std::pair<int, std::vector<std::pair<std::vector<int>, std::string>>> Engine::poly_terms(int i) const {
    const Poly& P = polys_.at(i);
    std::vector<std::pair<std::vector<int>, std::string>> out;
    int nv = P.level - 1;
    for (int j = 0; j <= P.deg; ++j) {
        const Coef& cf = P.coef[j];
        for (size_t t = 0; t < cf.c.size(); ++t) {
            std::vector<int> e(n_, 0);
            for (int v = 0; v < nv; ++v) e[v] = cf.e[t * nv + v];
            e[nv] = j;
            char* cs = fmpz_get_str(nullptr, 10, cf.c[t].v);
            out.push_back({e, std::string(cs)});
            flint_free(cs);
        }
    }
    return {P.level, out};
}

// The stack over node id: real roots of the polynomials ps grouped by value; the method used (with its precision).
int Engine::compute_stack(int id, const std::vector<int>& ps, std::vector<Group>& groups, std::vector<int>& nullified,
                          std::vector<Qb>& vals, slong& prec) {
    if (nodes_[id].rational) {
        rational_stack(id, ps, vals, groups, nullified);
        ++stat_rational;
        return M_RATIONAL;
    }
    // degenerate stacks are computed exactly over the field of the sample (a D5 tower over Q(alpha))
    for (prec = kPrec0; prec <= kMaxPrec; prec *= 2) {
        groups.clear();
        nullified.clear();
        Status s = numeric_stack(id, ps, prec, groups, nullified, true);
        if (s == OK) {
            ++stat_numeric;
            return M_NUMERIC;
        }
        if (s == FALLBACK) break;
    }
    for (prec = kPrec0; prec <= kMaxPrec; prec *= 2) {
        groups.clear();
        nullified.clear();
        Status st = field_stack(id, ps, prec, groups, nullified);
        if (st == FALLBACK) break;
        if (st == OK) {
            ++stat_nf;
            return M_NF;
        }
    }
    groups.clear();
    nullified.clear();
    exact_stack_groups(id, ps, vals, groups, nullified);
    ++stat_exact;
    prec = 0;
    return M_EXACT;
}

void Engine::lift(int id) {
    if (nodes_[id].nchild >= 0) return;
    check_deadline();
    for (int round = 0;; ++round) {
        bool full = false;
        std::vector<int> ps = stack_polys(id, full);
        std::vector<Group> groups;
        std::vector<int> nullified;
        std::vector<Qb> vals;
        slong prec = 0;
        int method = compute_stack(id, ps, groups, nullified, vals, prec);
        // a polynomial found to vanish identically by the stack computation (no coefficient chain decided it)
        bool again = false;
        int k = nodes_[id].level + 1;
        for (int p : nullified) {
            if (k < n_) {
                lazard_residue(id, p);
                again = true;
            } else if (!full) {
                if (nodes_[id].dim > 0) throw NotWellOriented(p);
                nodes_[id].force_full = true;
                again = true;
            }
        }
        if (again && round < 4) continue;
        if (again) throw UnsupportedDomainError("cad: internal error (Lazard residue vanishes)");
        make_children(id, groups, method == M_RATIONAL || method == M_EXACT ? &vals : nullptr, nullified, method,
                      prec, full);
        return;
    }
}

namespace {

struct ZPoly {
    fmpz_poly_t v;
    ZPoly() { fmpz_poly_init(v); }
    ZPoly(const ZPoly& o) { fmpz_poly_init(v); fmpz_poly_set(v, o.v); }
    ZPoly& operator=(const ZPoly& o) { fmpz_poly_set(v, o.v); return *this; }
    ~ZPoly() { fmpz_poly_clear(v); }
};

int qcmp(const Qb& a, const Ab& ba, const Qb& b, const Ab& bb) {
    if (!arb_overlaps(ba.v, bb.v)) return arf_cmp(arb_midref(ba.v), arb_midref(bb.v)) < 0 ? -1 : 1;
    return qqbar_cmp_re(a.v, b.v);
}

// Refine the balls of exact values until consecutive ones are disjoint.
void separate(std::vector<Qb>& vals, std::vector<Ab>& balls) {
    for (size_t i = 0; i + 1 < vals.size(); ++i) {
        for (slong prec = 128; arb_overlaps(balls[i].v, balls[i + 1].v); prec *= 2) {
            qqbar_get_arb(balls[i].v, vals[i].v, prec);
            qqbar_get_arb(balls[i + 1].v, vals[i + 1].v, prec);
            if (prec > (slong(1) << 20)) throw UnsupportedDomainError("cad: cannot separate two algebraic numbers");
        }
    }
}

}  // namespace

// The real roots of an irreducible primitive quadratic c x^2 + b x + a (positive leading coefficient) as qqbar
// numbers with real isolating enclosures (-b -+ sqrt(D)) / 2c, appended to rv/rb/ids; false if not separated.
static bool quadratic_roots(const fmpz_poly_struct* f, std::vector<Qb>& rv, std::vector<Ab>& rb, std::vector<int>& ids) {
    fmpz_t D;
    fmpz_init(D);
    fmpz_mul(D, f->coeffs + 1, f->coeffs + 1);
    fmpz_submul(D, f->coeffs + 0, f->coeffs + 2);
    fmpz_submul(D, f->coeffs + 0, f->coeffs + 2);
    fmpz_submul(D, f->coeffs + 0, f->coeffs + 2);
    fmpz_submul(D, f->coeffs + 0, f->coeffs + 2);
    int sg = fmpz_sgn(D);
    if (sg < 0) {
        fmpz_clear(D);
        return true;   // no real root
    }
    bool ok = false;
    if (sg > 0) {      // irreducible: D is not a square, two distinct irrational roots
        for (slong prec = 64; prec <= 1024 && !ok; prec *= 2) {
            arb_t s, lo, hi, c2;
            arb_init(s);
            arb_init(lo);
            arb_init(hi);
            arb_init(c2);
            arb_set_fmpz(s, D);
            arb_sqrt(s, s, prec);
            arb_set_fmpz(c2, f->coeffs + 2);
            arb_mul_2exp_si(c2, c2, 1);
            arb_set_fmpz(lo, f->coeffs + 1);
            arb_neg(lo, lo);
            arb_sub(lo, lo, s, prec);
            arb_div(lo, lo, c2, prec);
            arb_set_fmpz(hi, f->coeffs + 1);
            arb_neg(hi, hi);
            arb_add(hi, hi, s, prec);
            arb_div(hi, hi, c2, prec);
            if (!arb_overlaps(lo, hi)) {
                for (arb_srcptr r : {(arb_srcptr)lo, (arb_srcptr)hi}) {
                    rv.emplace_back();
                    fmpz_poly_set(QQBAR_POLY(rv.back().v), f);
                    acb_set_arb(QQBAR_ENCLOSURE(rv.back().v), r);
                    rb.emplace_back();
                    arb_set(rb.back().v, r);
                    ids.push_back((int)rv.size() - 1);
                }
                ok = true;
            }
            arb_clear(s);
            arb_clear(lo);
            arb_clear(hi);
            arb_clear(c2);
        }
    }
    fmpz_clear(D);
    return ok;
}

void Engine::rational_stack(int id, const std::vector<int>& ps, std::vector<Qb>& vals, std::vector<Group>& out,
                            std::vector<int>& nullified) {
    const Node& nd = nodes_[id];
    std::vector<int> pth = path(id);
    int nv = nd.level;
    std::vector<ZPoly> facs;
    std::vector<std::vector<int>> fac_roots;      // root ids of each distinct irreducible factor
    std::vector<Qb> rv;
    std::vector<Ab> rb;
    struct E { int root, poly, mult; };
    std::vector<E> entries;
    fmpz_t L, t;
    fmpz_init(L);
    fmpz_init(t);
    fmpz_poly_t P;
    fmpz_poly_init(P);
    fmpz_poly_factor_t fac;
    fmpz_poly_factor_init(fac);
    for (int pi : ps) {
        const Poly& p = polys_[pi];
        std::vector<Fq> cs(p.deg + 1);
        fmpz_one(L);
        for (int j = 0; j <= p.deg; ++j) {
            if (p.coef[j].c.empty()) continue;
            eval_coef_q(cs[j].v, p.coef[j], pth, nv);
            fmpz_lcm(L, L, fmpq_denref(cs[j].v));
        }
        fmpz_poly_zero(P);
        for (int j = 0; j <= p.deg; ++j) {
            if (fmpq_is_zero(cs[j].v)) continue;
            fmpz_divexact(t, L, fmpq_denref(cs[j].v));
            fmpz_mul(t, t, fmpq_numref(cs[j].v));
            fmpz_poly_set_coeff_fmpz(P, j, t);
        }
        if (fmpz_poly_is_zero(P)) { nullified.push_back(pi); continue; }
        if (fmpz_poly_degree(P) < 1) continue;
        if (fmpz_poly_degree(P) == 1) {        // linear: no factorisation needed
            fac->num = 0;
            fmpz_poly_factor_insert(fac, P, 1);
        } else {
            try {
                detail::univariate_budget(P);
            } catch (...) {
                fmpz_poly_factor_clear(fac);
                fmpz_poly_clear(P);
                fmpz_clear(L);
                fmpz_clear(t);
                throw;
            }
            fmpz_poly_factor(fac, P);
        }
        for (slong i = 0; i < fac->num; ++i) {
            fmpz_poly_struct* f = fac->p + i;
            fmpz_poly_content(t, f);
            if (!fmpz_is_one(t)) fmpz_poly_scalar_divexact_fmpz(f, f, t);
            if (fmpz_sgn(fmpz_poly_lead(f)) < 0) fmpz_poly_neg(f, f);
            size_t fi = 0;
            while (fi < facs.size() && !fmpz_poly_equal(facs[fi].v, f)) ++fi;
            if (fi == facs.size()) {
                facs.emplace_back();
                fmpz_poly_set(facs.back().v, f);
                fac_roots.emplace_back();
                slong d = fmpz_poly_degree(f);
                if (d == 1) {
                    fmpq_t r;
                    fmpq_init(r);
                    fmpz_neg(fmpq_numref(r), f->coeffs + 0);
                    fmpz_set(fmpq_denref(r), f->coeffs + 1);
                    fmpq_canonicalise(r);
                    rv.emplace_back();
                    qqbar_set_fmpq(rv.back().v, r);
                    rb.emplace_back();
                    arb_set_fmpq(rb.back().v, r, 128);
                    fmpq_clear(r);
                    fac_roots.back().push_back((int)rv.size() - 1);
                } else if (d == 2 && quadratic_roots(f, rv, rb, fac_roots.back())) {
                    // real quadratic roots from the formula (no complex root isolation)
                } else {
                    try {
                        detail::univariate_budget(f);
                    } catch (...) {
                        fmpz_poly_factor_clear(fac);
                        fmpz_poly_clear(P);
                        fmpz_clear(L);
                        fmpz_clear(t);
                        throw;
                    }
                    acb_ptr R = _acb_vec_init(d);
                    arb_fmpz_poly_complex_roots(R, f, 0, 64);
                    for (slong r = 0; r < d; ++r) {
                        if (!arb_is_zero(acb_imagref(R + r))) continue;
                        rv.emplace_back();
                        fmpz_poly_set(QQBAR_POLY(rv.back().v), f);
                        acb_set(QQBAR_ENCLOSURE(rv.back().v), R + r);
                        rb.emplace_back();
                        arb_set(rb.back().v, acb_realref(R + r));
                        fac_roots.back().push_back((int)rv.size() - 1);
                    }
                    _acb_vec_clear(R, d);
                }
            }
            for (int r : fac_roots[fi]) entries.push_back({r, pi, (int)fac->exp[i]});
        }
    }
    fmpz_poly_factor_clear(fac);
    fmpz_poly_clear(P);
    fmpz_clear(L);
    fmpz_clear(t);
    std::vector<int> order(rv.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return qcmp(rv[a], rb[a], rv[b], rb[b]) < 0; });
    std::vector<int> pos(rv.size());
    vals.clear();
    out.clear();
    std::vector<Ab> balls;
    for (size_t i = 0; i < order.size(); ++i) {
        pos[order[i]] = (int)i;
        vals.push_back(rv[order[i]]);
        balls.push_back(rb[order[i]]);
    }
    separate(vals, balls);
    out.resize(order.size());
    for (size_t i = 0; i < order.size(); ++i) arb_set(out[i].ball.v, balls[i].v);
    for (const E& e : entries) out[pos[e.root]].members.push_back({e.poly, e.mult});
}

void Engine::exact_stack_groups(int id, const std::vector<int>& ps, std::vector<Qb>& vals, std::vector<Group>& out,
                                std::vector<int>& nullified) {
    if (!exact_stack) throw UnsupportedDomainError("cad: no exact lifting available");
    auto res = exact_stack(id, ps);
    if (res.size() != ps.size()) throw UnsupportedDomainError("cad: exact lifting returned the wrong number of stacks");
    struct E { Qb v; Ab b; int poly, mult; };
    std::vector<E> es;
    for (size_t a = 0; a < ps.size(); ++a) {
        if (!res[a]) { nullified.push_back(ps[a]); continue; }
        for (auto& [v, m] : *res[a]) {
            es.push_back({v, Ab(), ps[a], m});
            qqbar_get_arb(es.back().b.v, v.v, 128);
        }
    }
    std::sort(es.begin(), es.end(), [](const E& a, const E& b) { return qcmp(a.v, a.b, b.v, b.b) < 0; });
    vals.clear();
    out.clear();
    std::vector<Ab> balls;
    for (size_t i = 0; i < es.size(); ++i) {
        if (i > 0 && qqbar_equal(es[i].v.v, vals.back().v)) {
            out.back().members.push_back({es[i].poly, es[i].mult});
            continue;
        }
        vals.push_back(es[i].v);
        balls.push_back(es[i].b);
        out.emplace_back();
        out.back().members.push_back({es[i].poly, es[i].mult});
    }
    separate(vals, balls);
    for (size_t i = 0; i < out.size(); ++i) arb_set(out[i].ball.v, balls[i].v);
}

Engine::Status Engine::numeric_stack(int id, const std::vector<int>& ps, slong prec, std::vector<Group>& out,
                                     std::vector<int>& nullified, bool quick) {
    ensure_prec(id, prec);
    const Node& nd = nodes_[id];
    std::vector<int> pth = path(id);
    int nv = nd.level;
    const Status unknown = (prec < kUnknownPrec && !quick) ? MORE : FALLBACK;
    std::vector<std::vector<Ab>> cs(ps.size());
    std::vector<int> fulldeg(ps.size(), 0);
    struct E { Ab ball; int a, mult; };   // a: index into ps
    std::vector<E> es;
    for (size_t a = 0; a < ps.size(); ++a) {
        const Poly& p = polys_[ps[a]];
        int d = p.deg;
        for (; d >= 0; --d) {
            int st = coef_state(p, d, nd);
            if (st == 1) continue;
            if (st == 0) break;
            Ab v;
            eval_coef_arb(v.v, p.coef[d], pth, nv, prec);
            if (!arb_contains_zero(v.v)) break;
            return unknown;
        }
        if (d < 0) { nullified.push_back(ps[a]); continue; }
        fulldeg[a] = d == p.deg;
        std::vector<Ab>& c = cs[a];
        c.resize(d + 1);
        for (int j = 0; j <= d; ++j)
            if (coef_state(p, j, nd) != 1) eval_coef_arb(c[j].v, p.coef[j], pth, nv, prec);
        if (d == 0) continue;
        int sq = -1;                                   // 1 squarefree, 0 a multiple root, -1 unknown
        if (d == 1) sq = 1;
        else if (p.disck && d >= p.deg - 1) sq = any_zero(nd, p.disc) ? 0 : 1;
        if (sq != 0) {
            auto r = isolate_simple(c, prec);
            if (!r) return sq == 1 ? MORE : unknown;
            for (auto& b : *r) es.push_back({b, (int)a, 1});
            continue;
        }
        // a unique double root (gcd(p, p') of degree one) located by S_1(p, p')
        std::vector<Ab> dc(d);
        for (int j = 1; j <= d; ++j) arb_mul_si(dc[j - 1].v, c[j].v, j, prec);
        Ab s1, s0, r;
        subres1(c, dc, prec, s1, s0);
        if (arb_contains_zero(s1.v)) return unknown;
        arb_div(r.v, s0.v, s1.v, prec);
        arb_neg(r.v, r.v);
        std::vector<Ab> q;
        if (!deflate2(c, r.v, prec, q)) return FALLBACK;
        auto qr = isolate_simple(q, prec);
        if (!qr) return MORE;
        for (auto& b : *qr) {
            if (arb_overlaps(b.v, r.v)) return MORE;
            es.push_back({b, (int)a, 1});
        }
        es.push_back({r, (int)a, 2});
    }
    std::sort(es.begin(), es.end(), [](const E& x, const E& y) { return mid_less(x.ball.v, y.ball.v); });
    // equal roots of different polynomials: only where the resultant vanishes and S_1 proves a unique common root
    std::vector<int> uf(es.size());
    std::iota(uf.begin(), uf.end(), 0);
    auto find = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
    std::map<std::pair<int, int>, int> decided;      // pair of ps indices -> 1 distinct roots, 0 handled
    for (size_t i = 0; i < es.size(); ++i) {
        for (size_t j = i + 1; j < es.size(); ++j) {
            if (!arb_overlaps(es[i].ball.v, es[j].ball.v)) continue;
            int a = es[i].a, b = es[j].a;
            if (a == b) return MORE;
            int pa = ps[a], pb = ps[b];
            auto it = res_.find({std::min(pa, pb), std::max(pa, pb)});
            if (it == res_.end()) return unknown;
            bool z = any_zero(nd, it->second);
            if (!z) return MORE;                     // provably distinct: separate them
            if (!fulldeg[a] && !fulldeg[b]) return unknown;
            Ab s1, s0, rc;
            subres1(cs[a], cs[b], prec, s1, s0);
            if (arb_contains_zero(s1.v)) return unknown;
            arb_div(rc.v, s0.v, s1.v, prec);
            arb_neg(rc.v, rc.v);
            int ia = -1, ib = -1, na = 0, nb = 0;
            for (size_t k = 0; k < es.size(); ++k) {
                if (!arb_overlaps(es[k].ball.v, rc.v)) continue;
                if (es[k].a == a) { ++na; ia = (int)k; }
                if (es[k].a == b) { ++nb; ib = (int)k; }
            }
            if (na == 0 || nb == 0) return FALLBACK;  // inconsistent: let the exact path decide
            if (na > 1 || nb > 1) return MORE;
            if (!((ia == (int)i && ib == (int)j) || (ia == (int)j && ib == (int)i))) return MORE;
            uf[find((int)i)] = find((int)j);
        }
    }
    std::map<int, int> gi;
    out.clear();
    for (size_t i = 0; i < es.size(); ++i) {
        int r = find((int)i);
        auto it = gi.find(r);
        if (it == gi.end()) {
            gi[r] = (int)out.size();
            out.emplace_back();
            arb_set(out.back().ball.v, es[i].ball.v);
            out.back().members.push_back({ps[es[i].a], es[i].mult});
        } else {
            Group& g = out[it->second];
            if (!arb_intersection(g.ball.v, g.ball.v, es[i].ball.v, prec)) return MORE;
            g.members.push_back({ps[es[i].a], es[i].mult});
        }
    }
    std::sort(out.begin(), out.end(), [](const Group& x, const Group& y) { return mid_less(x.ball.v, y.ball.v); });
    for (size_t i = 1; i < out.size(); ++i)
        if (arb_overlaps(out[i - 1].ball.v, out[i].ball.v)) return MORE;
    return OK;
}

void Engine::sector_sample(fmpq_t out, const Group* lo, const Group* hi) {
    fmpq_t a, b;
    fmpq_init(a);
    fmpq_init(b);
    if (!lo && !hi) {
        fmpq_zero(out);
    } else if (!lo) {
        lower_q(b, hi->ball.v);
        if (fmpq_sgn(b) > 0) {
            fmpq_zero(out);
        } else {
            fmpz_t z;
            fmpz_init(z);
            fmpz_cdiv_q(z, fmpq_numref(b), fmpq_denref(b));
            fmpz_sub_ui(z, z, 1);
            fmpz_set(fmpq_numref(out), z);
            fmpz_one(fmpq_denref(out));
            fmpz_clear(z);
        }
    } else if (!hi) {
        upper_q(a, lo->ball.v);
        if (fmpq_sgn(a) < 0) {
            fmpq_zero(out);
        } else {
            fmpz_t z;
            fmpz_init(z);
            fmpz_fdiv_q(z, fmpq_numref(a), fmpq_denref(a));
            fmpz_add_ui(z, z, 1);
            fmpz_set(fmpq_numref(out), z);
            fmpz_one(fmpq_denref(out));
            fmpz_clear(z);
        }
    } else {
        upper_q(a, lo->ball.v);
        lower_q(b, hi->ball.v);
        if (fmpq_cmp(a, b) >= 0) throw UnsupportedDomainError("cad: internal error (sector bounds overlap)");
        fmpq_simplest_between(out, a, b);
        if (fmpq_equal(out, a) || fmpq_equal(out, b)) {
            // the simplest number of a slightly smaller closed interval lies strictly inside
            fmpq_t w, a2, b2;
            fmpq_init(w);
            fmpq_init(a2);
            fmpq_init(b2);
            fmpq_sub(w, b, a);
            fmpq_div_2exp(w, w, 6);
            fmpq_add(a2, a, w);
            fmpq_sub(b2, b, w);
            fmpq_simplest_between(out, a2, b2);
            fmpq_clear(w);
            fmpq_clear(a2);
            fmpq_clear(b2);
        }
    }
    fmpq_clear(a);
    fmpq_clear(b);
}

void Engine::make_children(int id, std::vector<Group>& groups, const std::vector<Qb>* exact,
                           const std::vector<int>& nullified, int method, slong prec, bool full) {
    int m = (int)groups.size();
    std::map<int, int> cnt;
    std::vector<std::vector<std::pair<int, int>>> refs(m);
    for (int g = 0; g < m; ++g)
        for (auto [p, mult] : groups[g].members) {
            int& c = cnt[p];
            for (int i = 0; i < mult; ++i) refs[g].push_back({p, c + 1 + i});
            c += mult;
        }
    int c0 = (int)nodes_.size();
    if (c0 + 2 * m + 1 > kMaxNodes)  // about 0.5 GB of cells (the corpus needs 23000): the coded budget error instead of exhausting memory
        throw ExpansionBudgetExceeded("cad: more than " + std::to_string(kMaxNodes) + " cells");
    check_deadline();
    for (int i = 0; i <= 2 * m; ++i) {
        nodes_.emplace_back();
        Node& par = nodes_[id];
        Node& c = nodes_.back();
        c.parent = id;
        c.level = par.level + 1;
        c.zeros = par.zeros;
        c.full = full;
        c.nexact = par.nexact;
        c.nnum = par.nnum;
        for (int z : nullified) set_zero(c, z);
        for (auto [z, g] : par.subst) set_zero(c, z);
        if (i % 2 == 0) {
            sector_sample(c.q.v, i > 0 ? &groups[i / 2 - 1] : nullptr, i / 2 < m ? &groups[i / 2] : nullptr);
            c.ck = RAT;
            c.rational = par.rational;
            c.dim = par.dim + 1;
        } else {
            int g = i / 2;
            c.section = true;
            c.refs = refs[g];
            for (auto [p, mult] : groups[g].members) set_zero(c, p);
            c.dim = par.dim;
            if (exact) {
                const Qb& v = (*exact)[g];
                if (qqbar_is_rational(v.v)) {
                    c.ck = RAT;
                    qqbar_get_fmpq(c.q.v, v.v);
                    c.rational = par.rational;
                } else {
                    c.ck = EXACT;
                    qqbar_set(c.a.v, v.v);
                    c.rational = false;
                    ++c.nexact;
                }
            } else {
                c.ck = NUM;
                arb_set(c.ball.v, groups[g].ball.v);
                c.prec = prec;
                c.rational = false;
                ++c.nnum;
            }
        }
    }
    Node& par = nodes_[id];
    par.child0 = c0;
    par.nchild = 2 * m + 1;
    par.method = method;
    par.stack_prec = prec;
}

void Engine::refine_stack(int id, slong prec) {
    ++stat_refine;
    bool full = false;
    std::vector<int> ps = stack_polys(id, full);
    std::vector<Group> groups;
    std::vector<int> nullified;
    int m = (nodes_[id].nchild - 1) / 2;
    for (slong p = prec; p <= kMaxPrec; p *= 2) {
        groups.clear();
        nullified.clear();
        Status s = nodes_[id].method == M_NF ? field_stack(id, ps, p, groups, nullified)
                                             : numeric_stack(id, ps, p, groups, nullified, false);
        if (s == OK) {
            if ((int)groups.size() != m) throw UnsupportedDomainError("cad: internal error (stack changed on refinement)");
            for (int g = 0; g < m; ++g) {
                Node& c = nodes_[nodes_[id].child0 + 2 * g + 1];
                if (c.ck != NUM) continue;
                if (!arb_intersection(c.ball.v, c.ball.v, groups[g].ball.v, p)) arb_set(c.ball.v, groups[g].ball.v);
                c.prec = p;
            }
            nodes_[id].stack_prec = p;
            return;
        }
        if (s == FALLBACK) break;
    }
    std::vector<Qb> vals;
    groups.clear();
    nullified.clear();
    exact_stack_groups(id, ps, vals, groups, nullified);
    if ((int)groups.size() != m) throw UnsupportedDomainError("cad: internal error (exact stack differs)");
    for (int g = 0; g < m; ++g) {
        Node& c = nodes_[nodes_[id].child0 + 2 * g + 1];
        if (qqbar_is_rational(vals[g].v)) {
            c.ck = RAT;
            qqbar_get_fmpq(c.q.v, vals[g].v);
            arb_set_fmpq(c.ball.v, c.q.v, prec);
        } else {
            c.ck = EXACT;
            qqbar_set(c.a.v, vals[g].v);
            qqbar_get_arb(c.ball.v, c.a.v, prec);
        }
        c.prec = prec;
    }
    nodes_[id].method = M_EXACT;
}

// ------------------------------------------------------------------------------------------------ exact stacks over
// Q(alpha) and Q(alpha)(beta)

namespace {

using detail::F1;
using detail::Pol;
using detail::pdeg;
using detail::ptrim;
using detail::pdivrem;
using detail::pgcd;
using detail::pdiv;
using detail::pderiv;
using detail::psquarefree;

// The field of a sample with several irrational coordinates: Q(alpha)[beta_1]/(phi_1)...[beta_m]/(phi_m), alpha
// exact (FLINT nf), each phi_l monic and squarefree over the level below with beta_l as a root. D5 (dynamic
// evaluation, J. Della Dora, C. Dicrescenzo and D. Duval, EUROCAL 1985): an element that is not invertible modulo
// phi_l reveals a factor of phi_l, recorded with its level, and the computation restarts with the factor that has
// beta_l as a root. Elements: level 0 one nf element, level l a reduced polynomial in beta_l over level l - 1.
struct Split {};

struct TE {
    std::vector<F1::E> b;   // level 0: exactly one element
    std::vector<TE> c;      // level >= 1: coefficients (level - 1), trimmed
};

struct Tower {
    const F1& k;
    std::vector<std::vector<TE>> phi;   // phi[l - 1] for l = 1..m, over level l - 1
    mutable int split_level = 0;
    mutable std::vector<TE> split;
    explicit Tower(const F1& base) : k(base) {}
    int depth() const { return (int)phi.size(); }
};

// The field operations of one level of a tower, for the generic polynomial algorithms (Pol<Lev>).
struct Lev {
    const Tower& t;
    int l;
    using E = TE;
    Lev below() const { return Lev{t, l - 1}; }
    TE zero() const {
        TE r;
        if (l == 0) r.b.push_back(t.k.zero());
        return r;
    }
    TE one() const {
        TE r;
        if (l == 0) r.b.push_back(t.k.one());
        else r.c.push_back(below().one());
        return r;
    }
    bool is_zero(const TE& a) const { return l == 0 ? t.k.is_zero(a.b[0]) : a.c.empty(); }
    void trim(std::vector<TE>& p) const {
        Lev d = below();
        while (!p.empty() && d.is_zero(p.back())) p.pop_back();
    }
    void reduce(std::vector<TE>& a) const {   // modulo phi_l (monic)
        Lev d = below();
        trim(a);
        const std::vector<TE>& ph = t.phi[l - 1];
        int dg = (int)ph.size() - 1;
        TE tmp = d.zero();
        while ((int)a.size() - 1 >= dg) {
            int sh = (int)a.size() - 1 - dg;
            for (int i = 0; i < dg; ++i) {
                d.mul(tmp, a.back(), ph[i]);
                d.sub(a[sh + i], a[sh + i], tmp);
            }
            a.pop_back();
            trim(a);
        }
    }
    void add(TE& r, const TE& a, const TE& b) const {
        if (l == 0) {
            if (r.b.empty()) r.b.push_back(t.k.zero());
            t.k.add(r.b[0], a.b[0], b.b[0]);
            return;
        }
        Lev d = below();
        std::vector<TE> s(std::max(a.c.size(), b.c.size()), d.zero());
        for (size_t i = 0; i < a.c.size(); ++i) d.add(s[i], s[i], a.c[i]);
        for (size_t i = 0; i < b.c.size(); ++i) d.add(s[i], s[i], b.c[i]);
        trim(s);
        r.c = std::move(s);
    }
    void sub(TE& r, const TE& a, const TE& b) const {
        if (l == 0) {
            if (r.b.empty()) r.b.push_back(t.k.zero());
            t.k.sub(r.b[0], a.b[0], b.b[0]);
            return;
        }
        Lev d = below();
        std::vector<TE> s(std::max(a.c.size(), b.c.size()), d.zero());
        for (size_t i = 0; i < a.c.size(); ++i) d.add(s[i], s[i], a.c[i]);
        for (size_t i = 0; i < b.c.size(); ++i) d.sub(s[i], s[i], b.c[i]);
        trim(s);
        r.c = std::move(s);
    }
    void mul(TE& r, const TE& a, const TE& b) const {
        if (l == 0) {
            if (r.b.empty()) r.b.push_back(t.k.zero());
            t.k.mul(r.b[0], a.b[0], b.b[0]);
            return;
        }
        if (a.c.empty() || b.c.empty()) { r.c.clear(); return; }
        Lev d = below();
        std::vector<TE> s(a.c.size() + b.c.size() - 1, d.zero());
        TE tmp = d.zero();
        for (size_t i = 0; i < a.c.size(); ++i)
            for (size_t j = 0; j < b.c.size(); ++j) {
                d.mul(tmp, a.c[i], b.c[j]);
                d.add(s[i + j], s[i + j], tmp);
            }
        reduce(s);
        r.c = std::move(s);
    }
    void mul_si(TE& r, const TE& a, slong v) const {
        if (l == 0) {
            if (r.b.empty()) r.b.push_back(t.k.zero());
            t.k.mul_si(r.b[0], a.b[0], v);
            return;
        }
        Lev d = below();
        std::vector<TE> s = a.c;
        for (auto& x : s) d.mul_si(x, x, v);
        trim(s);
        r.c = std::move(s);
    }
    void inv(TE& r, const TE& a) const {
        if (l == 0) {
            if (r.b.empty()) r.b.push_back(t.k.zero());
            t.k.inv(r.b[0], a.b[0]);
            return;
        }
        // extended Euclid over level l - 1: s a = g (mod phi_l)
        Lev d = below();
        std::vector<TE> r0 = t.phi[l - 1], r1 = a.c, s0, s1{d.one()}, Q, R;
        trim(r1);
        if (r1.empty()) throw UnsupportedDomainError("cad: internal error (division by zero)");
        while (!r1.empty()) {
            pdivrem(d, Q, R, r0, r1);
            std::vector<TE> qs(Q.size() + s1.size(), d.zero());
            TE tmp = d.zero();
            for (size_t i = 0; i < Q.size(); ++i)
                for (size_t j = 0; j < s1.size(); ++j) {
                    d.mul(tmp, Q[i], s1[j]);
                    d.add(qs[i + j], qs[i + j], tmp);
                }
            std::vector<TE> sn(std::max(s0.size(), qs.size()), d.zero());
            for (size_t i = 0; i < s0.size(); ++i) d.add(sn[i], sn[i], s0[i]);
            for (size_t i = 0; i < qs.size(); ++i) d.sub(sn[i], sn[i], qs[i]);
            trim(sn);
            r0 = std::move(r1);
            r1 = std::move(R);
            s0 = std::move(s1);
            s1 = std::move(sn);
        }
        if (r0.size() > 1) {
            t.split_level = l;
            t.split = r0;
            throw Split{};
        }
        TE ig = d.zero();
        d.inv(ig, r0[0]);
        for (auto& x : s0) d.mul(x, x, ig);
        reduce(s0);
        r.c = std::move(s0);
    }
    // ball of an element at the coordinates balls[0] (alpha), balls[1] (beta_1), ...
    void ball(arb_t out, const TE& a, const std::vector<const arb_struct*>& balls, slong prec) const {
        if (l == 0) {
            t.k.ball(out, a.b[0], balls[0], prec);
            return;
        }
        Lev d = below();
        arb_zero(out);
        Ab c;
        for (int i = (int)a.c.size() - 1; i >= 0; --i) {
            arb_mul(out, out, balls[l], prec);
            d.ball(c.v, a.c[i], balls, prec);
            arb_add(out, out, c.v, prec);
        }
    }
};

}  // namespace


namespace {

struct BasisRoot {
    Ab ball;
    std::vector<std::pair<int, int>> members;
};

// Squarefree decomposition of every stack polynomial, a coprime basis of all the factors (each basis element knows
// which polynomials it divides and with which multiplicity), and the real roots of the basis elements, isolated
// numerically (they are simple and different basis elements share no root). 0 OK, 1 more precision needed.
template <class F, class BallFn>
int basis_roots(const F& K, std::vector<std::pair<int, Pol<F>>>& polys, BallFn ballfn, slong prec,
                std::vector<BasisRoot>& out, std::vector<int>& nullified) {
    struct BE {
        Pol<F> f;
        std::vector<std::pair<int, int>> members;
    };
    std::vector<BE> basis;
    for (auto& [pi, P] : polys) {
        ptrim(K, P);
        if (P.empty()) { nullified.push_back(pi); continue; }
        if (pdeg<F>(P) < 1) continue;
        for (auto& [g0, e] : psquarefree(K, P)) {
            Pol<F> g = g0;
            std::vector<BE> added;
            for (auto& b : basis) {
                if (pdeg<F>(g) < 1) break;
                Pol<F> h = pgcd(K, g, b.f);
                if (pdeg<F>(h) < 1) continue;
                BE common{h, b.members};
                common.members.push_back({pi, e});
                b.f = pdiv(K, b.f, h);
                g = pdiv(K, g, h);
                added.push_back(std::move(common));
            }
            basis.erase(std::remove_if(basis.begin(), basis.end(), [](const BE& b) { return pdeg<F>(b.f) < 1; }),
                        basis.end());
            for (auto& b : added) basis.push_back(std::move(b));
            if (pdeg<F>(g) >= 1) basis.push_back({g, {{pi, e}}});
        }
    }
    struct R {
        Ab ball;
        int b;
    };
    std::vector<R> rs;
    for (size_t b = 0; b < basis.size(); ++b) {
        std::vector<Ab> c(basis[b].f.size());
        for (size_t j = 0; j < c.size(); ++j) ballfn(c[j].v, basis[b].f[j]);
        auto rr = isolate_simple(c, prec);
        if (!rr) return 1;
        for (auto& x : *rr) rs.push_back({x, (int)b});
    }
    std::sort(rs.begin(), rs.end(), [](const R& x, const R& y) { return mid_less(x.ball.v, y.ball.v); });
    out.clear();
    for (size_t i = 0; i < rs.size(); ++i) {
        if (i > 0 && arb_overlaps(rs[i - 1].ball.v, rs[i].ball.v)) return 1;
        out.emplace_back();
        arb_set(out.back().ball.v, rs[i].ball.v);
        out.back().members = basis[rs[i].b].members;
    }
    return 0;
}

}  // namespace

struct Engine::Field {
    std::vector<int> irr;            // positions (in the path) of the irrational coordinates
    std::vector<int> pth;
    std::unique_ptr<F1> K1;
    std::unique_ptr<Tower> T;
    int depth() const { return (int)irr.size() - 1; }
};

// A sum of terms r alpha^a beta_1^e_1 ... over the rational coordinates, as an element of the top level.
void Engine::field_coef(const Field& fd, const std::vector<int>& pth, const Coef& cf, int nv, void* out) {
    const Tower& T = *fd.T;
    int top = fd.depth();
    Lev L{T, top};
    TE acc = L.zero();
    fmpq_t r, pw;
    fmpq_init(r);
    fmpq_init(pw);
    fmpq_poly_t a;
    fmpq_poly_init(a);
    std::vector<int> ex(fd.irr.size());
    for (size_t t = 0; t < cf.c.size(); ++t) {
        fmpz_set(fmpq_numref(r), cf.c[t].v);
        fmpz_one(fmpq_denref(r));
        std::fill(ex.begin(), ex.end(), 0);
        for (int v = 0; v < nv; ++v) {
            int x = cf.e[t * nv + v];
            if (!x) continue;
            auto it = std::find(fd.irr.begin(), fd.irr.end(), v);
            if (it != fd.irr.end()) { ex[it - fd.irr.begin()] = x; continue; }
            fmpq_pow_si(pw, nodes_[pth[v]].q.v, x);
            fmpq_mul(r, r, pw);
        }
        fmpq_poly_zero(a);
        fmpq_poly_set_coeff_fmpq(a, ex[0], r);
        TE e;
        e.b.push_back(fd.K1->from_poly(a));
        for (int l = 1; l <= top; ++l) {
            Lev Ll{T, l};
            TE up;
            up.c.assign(ex[l] + 1, Ll.below().zero());
            up.c[ex[l]] = std::move(e);
            Ll.reduce(up.c);
            e = std::move(up);
        }
        L.add(acc, acc, e);
    }
    fmpq_poly_clear(a);
    fmpq_clear(r);
    fmpq_clear(pw);
    *static_cast<TE*>(out) = std::move(acc);
}

// phi_l: the minimal polynomial of an exact beta_l, or the stack polynomial a validated beta_l is a root of, over
// level l - 1, made squarefree and monic.
bool Engine::field_level(Field& fd, int l) {
    Tower& T = *fd.T;
    Lev D{T, l - 1};
    const Node& B = nodes_[fd.pth[fd.irr[l]]];
    std::vector<TE> phi;
    if (B.ck == EXACT) {
        const fmpz_poly_struct* m = QQBAR_POLY(B.a.v);
        fmpq_poly_t c;
        fmpq_poly_init(c);
        for (slong i = 0; i <= fmpz_poly_degree(m); ++i) {
            fmpq_poly_zero(c);
            fmpq_poly_set_coeff_fmpz(c, 0, m->coeffs + i);
            TE e;
            e.b.push_back(fd.K1->from_poly(c));
            for (int j = 1; j < l; ++j) {
                TE up;
                up.c.push_back(std::move(e));
                Lev{T, j}.trim(up.c);
                e = std::move(up);
            }
            phi.push_back(std::move(e));
        }
        fmpq_poly_clear(c);
    } else {
        if (B.refs.empty()) return false;
        const Poly& p = polys_[B.refs[0].first];
        // the polynomial's coefficients over the coordinates before beta_l: a field of depth l - 1
        Field sub;
        sub.pth = std::vector<int>(fd.pth.begin(), fd.pth.begin() + fd.irr[l]);
        sub.irr = std::vector<int>(fd.irr.begin(), fd.irr.begin() + l);
        sub.K1.reset(fd.K1.release());
        sub.T.reset(fd.T.release());
        auto restore = [&]() {
            fd.K1.reset(sub.K1.release());
            fd.T.reset(sub.T.release());
        };
        int nv = (int)sub.pth.size();
        for (int j = 0; j <= p.deg; ++j) {
            TE e;
            field_coef(sub, sub.pth, p.coef[j], nv, &e);
            phi.push_back(std::move(e));
        }
        restore();
    }
    ptrim(D, phi);
    if (pdeg<Lev>(phi) < 1) return false;
    phi = pdiv(D, phi, pgcd(D, phi, pderiv(D, phi)));
    TE inv = D.zero();
    D.inv(inv, phi.back());
    for (auto& c : phi) D.mul(c, c, inv);
    T.phi.push_back(std::move(phi));
    return true;
}

// The field of the sample: alpha (the first irrational coordinate) must be exact; every later irrational coordinate
// adds a level. False when that is not possible (the caller uses the Python exact path).
bool Engine::field_setup(int id, Field& fd) {
    fd.pth = path(id);
    fd.irr.clear();
    for (int v = 0; v < (int)fd.pth.size(); ++v)
        if (nodes_[fd.pth[v]].ck != RAT) fd.irr.push_back(v);
    if (fd.irr.empty() || nodes_[fd.pth[fd.irr[0]]].ck != EXACT) return false;
    fd.K1 = std::make_unique<F1>(QQBAR_POLY(nodes_[fd.pth[fd.irr[0]]].a.v));
    fd.T = std::make_unique<Tower>(*fd.K1);
    return field_levels(fd);
}

// (Re)build the levels above the current ones; a zero divisor met on the way is resolved like any other.
bool Engine::field_levels(Field& fd) {
    for (int attempt = 0; attempt < 64; ++attempt) {
        try {
            for (int l = (int)fd.T->phi.size() + 1; l <= fd.depth(); ++l)
                if (!field_level(fd, l)) return false;
            return true;
        } catch (Split&) {
            field_split(fd, kPrec0);
        }
    }
    return false;
}

std::vector<const arb_struct*> Engine::field_balls(const Field& fd) {
    std::vector<const arb_struct*> b;
    for (int v : fd.irr) b.push_back(nodes_[fd.pth[v]].ball.v);
    return b;
}

// phi_L had a zero divisor: keep the factor (split or phi_L / split) that has beta_L as a root, drop the levels
// above (they are rebuilt).
void Engine::field_split(Field& fd, slong prec) {
    Tower& T = *fd.T;
    int L = T.split_level;
    Lev D{T, L - 1};
    std::vector<TE> g = T.split;
    TE inv = D.zero();
    D.inv(inv, g.back());
    for (auto& c : g) D.mul(c, c, inv);
    std::vector<TE> h = pdiv(D, T.phi[L - 1], g);
    T.phi.resize(L - 1);    // levels >= L are rebuilt from here
    int id = fd.pth.back();
    for (slong p = prec;; p *= 2) {
        if (p > kMaxPrec) throw UnsupportedDomainError("cad: cannot locate an algebraic number");
        ensure_prec(id, p);
        auto balls = field_balls(fd);
        Ab vg, vh, c;
        for (int pass = 0; pass < 2; ++pass) {
            const std::vector<TE>& q = pass ? h : g;
            Ab& v = pass ? vh : vg;
            arb_zero(v.v);
            for (int i = (int)q.size() - 1; i >= 0; --i) {
                arb_mul(v.v, v.v, balls[L], p);
                D.ball(c.v, q[i], balls, p);
                arb_add(v.v, v.v, c.v, p);
            }
        }
        if (!arb_contains_zero(vg.v)) { T.phi.push_back(std::move(h)); break; }
        if (!arb_contains_zero(vh.v)) { T.phi.push_back(std::move(g)); break; }
    }
}

Engine::Status Engine::field_stack(int id, const std::vector<int>& ps, slong prec, std::vector<Group>& out,
                                   std::vector<int>& nullified) {
    ensure_prec(id, prec);
    Field fd;
    if (!field_setup(id, fd)) return FALLBACK;
    int nv = (int)fd.pth.size();
    std::vector<BasisRoot> roots;
    for (int attempt = 0;; ++attempt) {
        if (attempt > 64) throw UnsupportedDomainError("cad: too many field splittings");
        nullified.clear();
        try {
            if (!field_levels(fd)) return FALLBACK;
            Lev K{*fd.T, fd.depth()};
            auto balls = field_balls(fd);
            std::vector<std::pair<int, Pol<Lev>>> polys;
            for (int pi : ps) {
                Pol<Lev> P;
                for (int j = 0; j <= polys_[pi].deg; ++j) {
                    P.push_back(K.zero());
                    field_coef(fd, fd.pth, polys_[pi].coef[j], nv, &P.back());
                }
                polys.push_back({pi, std::move(P)});
            }
            int st = basis_roots(K, polys, [&](arb_t o, const TE& e) { K.ball(o, e, balls, prec); }, prec, roots,
                                 nullified);
            if (st != 0) return MORE;
            break;
        } catch (Split&) {
            field_split(fd, prec);
        }
    }
    out.clear();
    for (auto& r : roots) {
        out.emplace_back();
        arb_set(out.back().ball.v, r.ball.v);
        out.back().members = r.members;
    }
    return OK;
}

// Does the non-lifted f vanish at the section a? Exactly: the gcd of f and a stack polynomial e that vanishes at a,
// over the field of the parent sample; its real roots are among the sections and are matched to them by their balls.
int Engine::field_common_root(int a, int f) {
    int par = nodes_[a].parent;
    if (nodes_[a].refs.empty()) return -1;
    int e = nodes_[a].refs[0].first;
    Field fd;
    if (!field_setup(par, fd)) return -1;
    int nv = (int)fd.pth.size();
    for (int attempt = 0; attempt <= 64; ++attempt) {
        try {
            if (!field_levels(fd)) return -1;
            Lev K{*fd.T, fd.depth()};
            Pol<Lev> E, G;
            for (int j = 0; j <= polys_[e].deg; ++j) {
                E.push_back(K.zero());
                field_coef(fd, fd.pth, polys_[e].coef[j], nv, &E.back());
            }
            for (int j = 0; j <= polys_[f].deg; ++j) {
                G.push_back(K.zero());
                field_coef(fd, fd.pth, polys_[f].coef[j], nv, &G.back());
            }
            ptrim(K, E);
            ptrim(K, G);
            if (G.empty()) return 0;               // f vanishes identically over the parent
            Pol<Lev> h = pgcd(K, E, G);
            if (pdeg<Lev>(h) < 1) return 1;
            h = pdiv(K, h, pgcd(K, h, pderiv(K, h)));
            for (slong prec = kPrec0; prec <= kMaxPrec; prec *= 2) {
                ensure_prec(par, prec);
                auto balls = field_balls(fd);
                std::vector<Ab> c(h.size());
                for (size_t j = 0; j < h.size(); ++j) K.ball(c[j].v, h[j], balls, prec);
                auto rr = isolate_simple(c, prec);
                if (!rr) continue;
                const Node& P = nodes_[par];
                bool ok = true, hit = false;
                for (auto& r : *rr) {
                    int cnt = 0, which = -1;
                    for (int i = 1; i < P.nchild; i += 2) {
                        int s = P.child0 + i;
                        coord_ball(s, prec);
                        if (arb_overlaps(nodes_[s].ball.v, r.v)) { ++cnt; which = s; }
                    }
                    if (cnt != 1) { ok = false; break; }
                    if (which == a) hit = true;
                }
                if (ok) return hit ? 0 : 1;
            }
            return -1;
        } catch (Split&) {
            field_split(fd, kPrec0);
        }
    }
    return -1;
}

bool Engine::coef_balls(int poly, int id, slong prec, std::vector<Ab>& c, bool& fulldeg) {
    const Poly& p = polys_[poly];
    const Node& nd = nodes_[id];
    std::vector<int> pth = path(id);
    int nv = nd.level;
    int d = p.deg;
    for (; d >= 0; --d) {
        int st = coef_state(p, d, nd);
        if (st == 1) continue;
        if (st == 0) break;
        Ab v;
        eval_coef_arb(v.v, p.coef[d], pth, nv, prec);
        if (!arb_contains_zero(v.v)) break;
        return false;
    }
    fulldeg = d == p.deg;
    c.assign(std::max(d + 1, 0), Ab());
    for (int j = 0; j <= d; ++j)
        if (coef_state(p, j, nd) != 1) eval_coef_arb(c[j].v, p.coef[j], pth, nv, prec);
    return true;
}

// Does the non-lifted polynomial f vanish at the sample of the section a? 0 yes, 1 no (proved), -1 unknown. A
// lifted polynomial e of the stack vanishes at a; if res(e, f) is nonzero over the parent, f does not vanish; if it
// is zero and S_1(e, f) has a nonzero leading coefficient, e and f have exactly one common root (real), and f
// vanishes at a exactly when a is the only section of the stack that meets it.
int Engine::common_root_test(int a, int f) {
    if (!nodes_[a].section) return -1;
    int par = nodes_[a].parent;
    std::vector<std::pair<int, int>> refs = nodes_[a].refs;
    for (auto [e, j] : refs) {
        auto it = res_.find({std::min(e, f), std::max(e, f)});
        if (it == res_.end()) continue;
        if (!any_zero(nodes_[par], it->second)) return 1;
        for (slong prec = kPrec0; prec <= kUnknownPrec; prec *= 2) {
            ensure_prec(par, prec);
            std::vector<Ab> ce, cf;
            bool fe = false, ff = false;
            if (!coef_balls(e, par, prec, ce, fe) || !coef_balls(f, par, prec, cf, ff)) continue;
            if (cf.size() == 1) return 1;            // f is a nonzero constant over the parent
            if (ce.size() < 2 || cf.empty()) break;
            if (!fe && !ff) break;
            Ab s1, s0, rc;
            subres1(ce, cf, prec, s1, s0);
            if (arb_contains_zero(s1.v)) continue;
            arb_div(rc.v, s0.v, s1.v, prec);
            arb_neg(rc.v, rc.v);
            int hit = -1, cnt = 0;
            const Node& P = nodes_[par];
            for (int i = 1; i < P.nchild; i += 2) {
                int c = P.child0 + i;
                coord_ball(c, prec);
                if (arb_overlaps(nodes_[c].ball.v, rc.v)) { ++cnt; hit = c; }
            }
            if (cnt == 1) return hit == a ? 0 : 1;
            if (cnt == 0) break;
        }
    }
    return -1;
}

// ------------------------------------------------------------------------------------------------ exact coordinates

// The coordinate of node id as an exact algebraic number. A validated numeric root of the stack polynomial
// P(x_1, ..., x_k, y) is a root of the norm Res_{t_1}(m_1, ... Res_{t_m}(m_m, P(t, y))) over the irrational
// coordinates of the parent (made exact first, with minimal polynomials m_i); the irreducible factor and the root
// that meet the ball are found by refining the ball. False when the norm vanishes identically.
bool Engine::make_exact(int id) {
    Node& nd0 = nodes_[id];
    if (nd0.ck != NUM) return true;
    if (nd0.refs.empty()) return false;
    std::vector<int> ppth = path(nd0.parent);
    std::vector<int> irr;
    for (int v = 0; v < (int)ppth.size(); ++v) {
        if (!make_exact(ppth[v])) return false;
        if (nodes_[ppth[v]].ck == EXACT) irr.push_back(v);
    }
    const Poly& p = polys_[nodes_[id].refs[0].first];
    int m = (int)irr.size();
    int nvar = m + 1;                    // t_1..t_m, y
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_ctx_init(ctx, nvar, ORD_LEX);
    fmpz_mpoly_t P, M, R;
    fmpz_mpoly_init(P, ctx);
    fmpz_mpoly_init(M, ctx);
    fmpz_mpoly_init(R, ctx);
    // P with the rational coordinates substituted (denominators cleared)
    std::vector<std::pair<std::vector<ulong>, Fq>> terms;
    fmpz_t L;
    fmpz_init(L);
    fmpz_one(L);
    int nv = p.level - 1;
    fmpq_t r, pw;
    fmpq_init(r);
    fmpq_init(pw);
    for (int j = 0; j <= p.deg; ++j) {
        const Coef& cf = p.coef[j];
        for (size_t t = 0; t < cf.c.size(); ++t) {
            std::vector<ulong> ex(nvar, 0);
            ex[m] = (ulong)j;
            fmpz_set(fmpq_numref(r), cf.c[t].v);
            fmpz_one(fmpq_denref(r));
            for (int v = 0; v < nv; ++v) {
                int x = cf.e[t * nv + v];
                if (!x) continue;
                auto it = std::find(irr.begin(), irr.end(), v);
                if (it != irr.end()) { ex[it - irr.begin()] = (ulong)x; continue; }
                fmpq_pow_si(pw, nodes_[ppth[v]].q.v, x);
                fmpq_mul(r, r, pw);
            }
            terms.push_back({ex, Fq()});
            fmpq_set(terms.back().second.v, r);
            fmpz_lcm(L, L, fmpq_denref(r));
        }
    }
    fmpz_t c;
    fmpz_init(c);
    for (auto& [ex, q] : terms) {
        fmpz_divexact(c, L, fmpq_denref(q.v));
        fmpz_mul(c, c, fmpq_numref(q.v));
        fmpz_mpoly_t T;
        fmpz_mpoly_init(T, ctx);
        fmpz_mpoly_set_coeff_fmpz_ui(T, c, ex.data(), ctx);
        fmpz_mpoly_add(P, P, T, ctx);
        fmpz_mpoly_clear(T, ctx);
    }
    bool ok = true;
    for (int i = m - 1; i >= 0 && ok; --i) {
        const fmpz_poly_struct* mi = QQBAR_POLY(nodes_[ppth[irr[i]]].a.v);
        fmpz_mpoly_zero(M, ctx);
        for (slong e = 0; e <= fmpz_poly_degree(mi); ++e) {
            std::vector<ulong> ex(nvar, 0);
            ex[i] = (ulong)e;
            fmpz_mpoly_set_coeff_fmpz_ui(M, mi->coeffs + e, ex.data(), ctx);
        }
        detail::resultant(R, M, P, i, ctx);
        ok = !fmpz_mpoly_is_zero(R, ctx);
        fmpz_mpoly_swap(P, R, ctx);
    }
    fmpz_poly_t N;
    fmpz_poly_init(N);
    if (ok) ok = fmpz_mpoly_get_fmpz_poly(N, P, m, ctx) && fmpz_poly_degree(N) >= 1;
    fmpz_clear(c);
    fmpz_clear(L);
    fmpq_clear(r);
    fmpq_clear(pw);
    fmpz_mpoly_clear(P, ctx);
    fmpz_mpoly_clear(M, ctx);
    fmpz_mpoly_clear(R, ctx);
    fmpz_mpoly_ctx_clear(ctx);
    if (!ok) {
        fmpz_poly_clear(N);
        return false;
    }
    try {
        detail::univariate_budget(N);
    } catch (...) {
        fmpz_poly_clear(N);
        throw;
    }
    fmpz_poly_factor_t fac;
    fmpz_poly_factor_init(fac);
    fmpz_poly_factor(fac, N);
    fmpz_poly_clear(N);
    bool found = false;
    for (slong prec = kPrec0; prec <= kMaxPrec && !found; prec *= 2) {
        coord_ball(id, prec);
        const arb_struct* b = nodes_[id].ball.v;
        int cnt = 0;
        Qb cand;
        for (slong i = 0; i < fac->num && cnt < 2; ++i) {
            fmpz_poly_struct* f = fac->p + i;
            slong d = fmpz_poly_degree(f);
            if (fmpz_sgn(fmpz_poly_lead(f)) < 0) fmpz_poly_neg(f, f);
            if (d == 1) {
                fmpq_t q;
                fmpq_init(q);
                fmpz_neg(fmpq_numref(q), f->coeffs);
                fmpz_set(fmpq_denref(q), f->coeffs + 1);
                fmpq_canonicalise(q);
                Ab qb;
                arb_set_fmpq(qb.v, q, prec);
                if (arb_overlaps(qb.v, b)) { ++cnt; qqbar_set_fmpq(cand.v, q); }
                fmpq_clear(q);
                continue;
            }
            try {
                detail::univariate_budget(f);
            } catch (...) {
                fmpz_poly_factor_clear(fac);
                throw;
            }
            acb_ptr R2 = _acb_vec_init(d);
            arb_fmpz_poly_complex_roots(R2, f, 0, prec);
            for (slong k = 0; k < d; ++k) {
                if (!arb_is_zero(acb_imagref(R2 + k))) continue;
                if (!arb_overlaps(acb_realref(R2 + k), b)) continue;
                ++cnt;
                fmpz_poly_set(QQBAR_POLY(cand.v), f);
                acb_set(QQBAR_ENCLOSURE(cand.v), R2 + k);
            }
            _acb_vec_clear(R2, d);
        }
        if (cnt == 1) {
            Node& nd = nodes_[id];
            if (qqbar_is_rational(cand.v)) {
                nd.ck = RAT;
                qqbar_get_fmpq(nd.q.v, cand.v);
            } else {
                nd.ck = EXACT;
                qqbar_set(nd.a.v, cand.v);
                ++nd.nexact;
                --nd.nnum;
            }
            nd.prec = 0;
            found = true;
        }
    }
    fmpz_poly_factor_clear(fac);
    return found;
}

// ------------------------------------------------------------------------------------------------ signs and truth

int Engine::poly_sign(int id, int f) {
    const Poly& P = polys_[f];
    int lev = P.level;
    int a = id;
    while (nodes_[a].level > lev) a = nodes_[a].parent;
    if (nodes_[a].level != lev) throw UnsupportedDomainError("cad: internal error (sign below the polynomial level)");
    if (is_zero_at(nodes_[a], f)) return 0;
    bool known = P.lifted || nodes_[a].full;
    std::vector<int> pth = path(a);
    if (nodes_[a].rational) {
        fmpq_t acc, c;
        fmpq_init(acc);
        fmpq_init(c);
        const fmpq* x = nodes_[pth[lev - 1]].q.v;
        for (int j = P.deg; j >= 0; --j) {
            fmpq_mul(acc, acc, x);
            if (!P.coef[j].c.empty()) {
                eval_coef_q(c, P.coef[j], pth, lev - 1);
                fmpq_add(acc, acc, c);
            }
        }
        int s = fmpq_sgn(acc);
        fmpq_clear(acc);
        fmpq_clear(c);
        if (s == 0 && known) throw UnsupportedDomainError("cad: internal error (unexpected zero)");
        return s;
    }
    if (!known) {
        int z = common_root_test(a, f);
        if (z < 0 && nodes_[a].section) z = field_common_root(a, f);
        if (z == 0) return 0;
        if (z == 1) known = true;
    }
    Ab acc, c;
    for (slong prec = kPrec0; prec <= kMaxPrec; prec *= 2) {
        if (!known && prec > kUnknownPrec) break;
        ensure_prec(a, prec);
        const arb_struct* x = nodes_[pth[lev - 1]].ball.v;
        arb_zero(acc.v);
        for (int j = P.deg; j >= 0; --j) {
            arb_mul(acc.v, acc.v, x, prec);
            if (!P.coef[j].c.empty()) {
                eval_coef_arb(c.v, P.coef[j], pth, lev - 1, prec);
                arb_add(acc.v, acc.v, c.v, prec);
            }
        }
        if (!arb_contains_zero(acc.v)) return arb_is_positive(acc.v) ? 1 : -1;
        check_deadline();
    }
    ++stat_callback_sign;
    if (!exact_sign) throw UnsupportedDomainError("cad: cannot decide a sign");
    return exact_sign(a, f);
}

int Engine::coef_sign(int id, int f, int j) {
    const Poly& P = polys_[f];
    if (nodes_[id].level != P.level - 1) throw UnsupportedDomainError("cad: coef_sign at the wrong level");
    if (j < 0 || j > P.deg) return 0;
    int st = coef_state(P, j, nodes_[id]);
    if (st == 1) return 0;
    std::vector<int> pth = path(id);
    int nv = P.level - 1;
    if (nodes_[id].rational) {
        fmpq_t c;
        fmpq_init(c);
        eval_coef_q(c, P.coef[j], pth, nv);
        int s = fmpq_sgn(c);
        fmpq_clear(c);
        return s;
    }
    Ab c;
    for (slong prec = kPrec0; prec <= (st == 0 ? kMaxPrec : kUnknownPrec); prec *= 2) {
        ensure_prec(id, prec);
        eval_coef_arb(c.v, P.coef[j], pth, nv, prec);
        if (!arb_contains_zero(c.v)) return arb_is_positive(c.v) ? 1 : -1;
    }
    return 2;  // undecided
}

int Engine::atom_sign(int id, const AtomInput& at) {
    int s = at.sign;
    if (s == 0) return 0;
    for (auto [f, e] : at.factors) {
        int a = id;
        while (nodes_[a].level > polys_[f].level) a = nodes_[a].parent;
        if (is_zero_at(nodes_[a], f)) return 0;
    }
    for (auto [f, e] : at.factors) {
        int sf = poly_sign(id, f);
        if (sf == 0) return 0;
        if ((e & 1) && sf < 0) s = -s;
    }
    return s;
}

bool Engine::eval_tree(int id, int t, std::vector<int>& cache) {
    const TreeInput& T = tree_[t];
    // atoms of lifted polynomials first: their signs are cheap and decide most conjunctions (an equational
    // constraint is false off its sections, where the other polynomials may even vanish at the sample)
    auto cheap = [&](int c) {
        const TreeInput& C = tree_[c];
        if (C.type != 2) return C.type == 3;
        for (auto [f, e] : atoms_[C.args[0]].factors)
            if (!polys_[f].lifted) return false;
        return true;
    };
    switch (T.type) {
        case 0:
            for (int pass = 0; pass < 2; ++pass)
                for (int c : T.args)
                    if (cheap(c) == (pass == 0) && !eval_tree(id, c, cache)) return false;
            return true;
        case 1:
            for (int pass = 0; pass < 2; ++pass)
                for (int c : T.args)
                    if (cheap(c) == (pass == 0) && eval_tree(id, c, cache)) return true;
            return false;
        case 2: {
            int ai = T.args[0];
            if (cache[ai] == 2) cache[ai] = atom_sign(id, atoms_[ai]);
            int s = cache[ai];
            switch (atoms_[ai].op) {
                case 0: return s < 0;
                case 1: return s <= 0;
                case 2: return s > 0;
                case 3: return s >= 0;
                case 4: return s == 0;
                default: return s != 0;
            }
        }
        default:
            return T.args.at(0) != 0;
    }
}

int Engine::truth_at(int id) {
    if (nodes_[id].truth >= 0) return nodes_[id].truth;
    if ((++truth_calls_ & 255) == 0) check_deadline();
    std::vector<int> cache(atoms_.size(), 2);
    int t = tree_.empty() ? 1 : (eval_tree(id, (int)tree_.size() - 1, cache) ? 1 : 0);
    nodes_[id].truth = t;
    return t;
}

// Truth of the formula over the whole cylinder above node id when the atoms of its level and below decide it
// (three-valued evaluation: an atom with a factor of a higher level is unknown unless a known zero decides it);
// -1 when they do not. Used to stop lifting early (partial CAD, also for decompositions).
int Engine::partial_truth(int id) {
    int k = nodes_[id].level;
    if (k == 0 || tree_.empty()) return -1;
    std::vector<int> cache(atoms_.size(), 3);
    std::function<int(int)> ev = [&](int t) -> int {
        const TreeInput& T = tree_[t];
        if (T.type == 3) return T.args.at(0) != 0;
        if (T.type == 2) {
            int ai = T.args[0];
            if (cache[ai] == 3) {
                const AtomInput& at = atoms_[ai];
                int s = at.sign;
                bool unknown = false;
                for (auto [f, e] : at.factors) {
                    if (polys_[f].level > k) { unknown = true; continue; }
                    int a = id;
                    while (nodes_[a].level > polys_[f].level) a = nodes_[a].parent;
                    if (is_zero_at(nodes_[a], f)) s = 0;
                }
                if (s != 0 && unknown) {
                    cache[ai] = 2;
                } else {
                    for (auto [f, e] : at.factors) {
                        if (s == 0) break;
                        int sf = poly_sign(id, f);
                        if (sf == 0) s = 0;
                        else if ((e & 1) && sf < 0) s = -s;
                    }
                    cache[ai] = s;
                }
            }
            int s = cache[ai];
            if (s == 2) return -1;
            switch (atoms_[ai].op) {
                case 0: return s < 0;
                case 1: return s <= 0;
                case 2: return s > 0;
                case 3: return s >= 0;
                case 4: return s == 0;
                default: return s != 0;
            }
        }
        bool is_and = T.type == 0;
        int res = is_and ? 1 : 0;
        for (int c : T.args) {
            int v = ev(c);
            if (is_and && v == 0) return 0;
            if (!is_and && v == 1) return 1;
            if (v < 0) res = -1;
        }
        return res;
    };
    return ev((int)tree_.size() - 1);
}

bool Engine::decide(int id) {
    int k = nodes_[id].level;
    if (k == n_) return truth_at(id) != 0;
    int pt = partial_truth(id);
    if (pt >= 0) return pt == 1;
    int q = quant_.at(k);
    lift(id);
    int c0 = nodes_[id].child0, nc = nodes_[id].nchild;
    for (int pass = 0; pass < 2; ++pass)
        for (int i = pass; i < nc; i += 2) {
            bool t = decide(c0 + i);
            if (q != 2 && t) return true;
            if (q == 2 && !t) return false;
        }
    return q == 2;
}

void Engine::build(int m, bool early) {
    std::vector<int> frontier{0};
    for (int lev = 0; lev < m; ++lev) {
        std::vector<int> next;
        for (int id : frontier) {
            if (early && lev > 0) {
                int pt = partial_truth(id);
                if (pt >= 0) {           // decided over the whole cylinder: a leaf of the output tree
                    nodes_[id].truth = pt;
                    continue;
                }
            }
            lift(id);
            for (int i = 0; i < nodes_[id].nchild; ++i) next.push_back(nodes_[id].child0 + i);
        }
        frontier.swap(next);
    }
    for (int id : frontier) nodes_[id].truth = decide(id) ? 1 : 0;
}

bool Engine::decide_root() { return decide(0); }

void Engine::search_rec(int id, int want, std::vector<int>& out) {
    if ((int)out.size() >= want) return;
    if (nodes_[id].level == n_) {
        if (truth_at(id)) out.push_back(id);
        return;
    }
    if (partial_truth(id) == 0) return;
    lift(id);
    int c0 = nodes_[id].child0, nc = nodes_[id].nchild;
    for (int pass = 0; pass < 2; ++pass)
        for (int i = pass; i < nc; i += 2) {
            search_rec(c0 + i, want, out);
            if ((int)out.size() >= want) return;
        }
}

std::vector<int> Engine::search(int want) {
    std::vector<int> out;
    if (want > 0) search_rec(0, want, out);
    return out;
}

std::vector<Fq> Engine::more_points(int leaf, int count) {
    std::vector<Fq> out;
    const Node& nd = nodes_[leaf];
    if (nd.section || nd.level == 0) return out;
    const Node& par = nodes_[nd.parent];
    int idx = leaf - par.child0;
    Fq cur = nd.q;
    Fq hi;
    bool has_hi = idx + 1 < par.nchild;
    if (has_hi) {
        int s = par.child0 + idx + 1;
        coord_ball(s, kPrec0);
        lower_q(hi.v, nodes_[s].ball.v);
    }
    for (int i = 0; i < count; ++i) {
        Fq nx;
        if (!has_hi) {
            fmpq_add_si(nx.v, cur.v, 1);
        } else {
            if (fmpq_cmp(cur.v, hi.v) >= 0) break;
            Fq w, a2, b2;
            fmpq_sub(w.v, hi.v, cur.v);
            fmpq_div_2exp(w.v, w.v, 6);
            fmpq_add(a2.v, cur.v, w.v);
            fmpq_sub(b2.v, hi.v, w.v);
            fmpq_simplest_between(nx.v, a2.v, b2.v);
        }
        out.push_back(nx);
        cur = nx;
    }
    return out;
}

}  // namespace wolfsymb::cad
