// Goncharov multiple polylogarithms G(a; y) and harmonic polylogarithms in
// ball arithmetic, by Taylor continuation of the iterated integrals along a
// path. See polylog.hpp for the conventions.
#include "polylog/polylog.hpp"
#include "core/cite.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <functional>
#include <map>
#include <utility>

#include <flint/arb.h>
#include <flint/fmpz.h>
#include <flint/mag.h>

#include "core/deadline.hpp"
#include "core/error.hpp"

namespace wolfsymb {
namespace polylog {

// ---------------------------------------------------------------- words

std::vector<std::pair<std::vector<int>, long>> shuffle(const std::vector<int>& a, const std::vector<int>& b) {
    // a ⧢ b = a1 (a' ⧢ b) + b1 (a ⧢ b'), by positions (multiplicities kept).
    std::map<std::vector<int>, long> acc;
    std::vector<int> cur;
    std::function<void(size_t, size_t)> rec = [&](size_t i, size_t j) {
        if (i == a.size() && j == b.size()) { acc[cur] += 1; return; }
        if (i < a.size()) { cur.push_back(a[i]); rec(i + 1, j); cur.pop_back(); }
        if (j < b.size()) { cur.push_back(b[j]); rec(i, j + 1); cur.pop_back(); }
    };
    rec(0, 0);
    return {acc.begin(), acc.end()};
}

namespace {

// remove_trailing_zeros with an arbitrary zero letter.
std::vector<std::vector<std::pair<std::vector<int>, long>>> trailing(const std::vector<int>& a, int zero) {
    size_t m = 0;
    while (m < a.size() && a[a.size() - 1 - m] == zero) ++m;
    if (m == a.size()) throw UnsupportedDomainError("G: the word has only zero letters");
    if (m == 0) return {{{a, 1}}};
    // G(u c 0^m) = sum_i G(0^i) (-1)^(m-i) sum_{v in u ⧢ 0^(m-i)} G(v c): the
    // shuffle G(0^i) G((u ⧢ 0^(m-i)) c) puts j zeros after c with weight
    // C(m-j, i-j), and sum_i (-1)^(m-i) C(m-j, i-j) = [j = m].
    std::vector<int> u(a.begin(), a.end() - (long)m - 1);
    int c = a[a.size() - m - 1];
    std::vector<std::vector<std::pair<std::vector<int>, long>>> out(m + 1);
    for (size_t i = 0; i <= m; ++i) {
        long sign = (m - i) % 2 ? -1 : 1;
        for (auto& [v, n] : shuffle(u, std::vector<int>(m - i, zero))) {
            std::vector<int> w = v;
            w.push_back(c);
            out[i].push_back({w, sign * n});
        }
    }
    return out;
}

}  // namespace

std::vector<std::vector<std::pair<std::vector<int>, long>>> remove_trailing_zeros(const std::vector<int>& a) {
    return trailing(a, 0);
}

std::vector<int> hpl_a_notation(const std::vector<int>& m) {
    bool mnote = false, zero = false;
    for (int x : m) {
        if (std::abs(x) > 1) mnote = true;
        if (x == 0) zero = true;
    }
    if (!mnote) return m;
    if (zero) throw UnsupportedDomainError("hpl: a word mixes the m-notation (|m| > 1) and the a-notation (0)");
    std::vector<int> a;
    for (int x : m) {
        if (std::abs(x) > 10000) throw UnsupportedDomainError("hpl: index too large");
        for (int i = 1; i < std::abs(x); ++i) a.push_back(0);
        a.push_back(x > 0 ? 1 : -1);
    }
    return a;
}

// ---------------------------------------------------------------- scalars

namespace {

// The engine runs in real arithmetic when the path stays on the real axis.
template <class T>
struct Ops;

template <>
struct Ops<acb_struct> {
    static void init(acb_ptr x) { acb_init(x); }
    static void clear(acb_ptr x) { acb_clear(x); }
    static void zero(acb_ptr x) { acb_zero(x); }
    static void one(acb_ptr x) { acb_one(x); }
    static void set(acb_ptr r, acb_srcptr a) { acb_set(r, a); }
    static void add(acb_ptr r, acb_srcptr a, acb_srcptr b, slong p) { acb_add(r, a, b, p); }
    static void sub(acb_ptr r, acb_srcptr a, acb_srcptr b, slong p) { acb_sub(r, a, b, p); }
    static void mul(acb_ptr r, acb_srcptr a, acb_srcptr b, slong p) { acb_mul(r, a, b, p); }
    static void div(acb_ptr r, acb_srcptr a, acb_srcptr b, slong p) { acb_div(r, a, b, p); }
    static void mul_ui(acb_ptr r, acb_srcptr a, ulong k, slong p) { acb_mul_ui(r, a, k, p); }
    static void div_ui(acb_ptr r, acb_srcptr a, ulong k, slong p) { acb_div_ui(r, a, k, p); }
    static void mag(mag_t m, acb_srcptr a) { acb_get_mag(m, a); }
    static void mag_lower(mag_t m, acb_srcptr a) { acb_get_mag_lower(m, a); }
    static void add_error(acb_ptr r, const mag_t e) { acb_add_error_mag(r, e); }
    static void from_acb(acb_ptr r, acb_srcptr a) { acb_set(r, a); }
    static void to_acb(acb_ptr r, acb_srcptr a) { acb_set(r, a); }
};

template <>
struct Ops<arb_struct> {
    static void init(arb_ptr x) { arb_init(x); }
    static void clear(arb_ptr x) { arb_clear(x); }
    static void zero(arb_ptr x) { arb_zero(x); }
    static void one(arb_ptr x) { arb_one(x); }
    static void set(arb_ptr r, arb_srcptr a) { arb_set(r, a); }
    static void add(arb_ptr r, arb_srcptr a, arb_srcptr b, slong p) { arb_add(r, a, b, p); }
    static void sub(arb_ptr r, arb_srcptr a, arb_srcptr b, slong p) { arb_sub(r, a, b, p); }
    static void mul(arb_ptr r, arb_srcptr a, arb_srcptr b, slong p) { arb_mul(r, a, b, p); }
    static void div(arb_ptr r, arb_srcptr a, arb_srcptr b, slong p) { arb_div(r, a, b, p); }
    static void mul_ui(arb_ptr r, arb_srcptr a, ulong k, slong p) { arb_mul_ui(r, a, k, p); }
    static void div_ui(arb_ptr r, arb_srcptr a, ulong k, slong p) { arb_div_ui(r, a, k, p); }
    static void mag(mag_t m, arb_srcptr a) { arb_get_mag(m, a); }
    static void mag_lower(mag_t m, arb_srcptr a) { arb_get_mag_lower(m, a); }
    static void add_error(arb_ptr r, const mag_t e) { arb_add_error_mag(r, e); }
    static void from_acb(arb_ptr r, acb_srcptr a) { arb_set(r, acb_realref(a)); }
    static void to_acb(acb_ptr r, arb_srcptr a) { acb_set_arb(r, a); }
};

template <class T>
class Vec {
public:
    explicit Vec(size_t n = 0) : v_(n) {
        for (auto& x : v_) Ops<T>::init(&x);
    }
    ~Vec() {
        for (auto& x : v_) Ops<T>::clear(&x);
    }
    Vec(const Vec&) = delete;
    Vec& operator=(const Vec&) = delete;
    T* operator[](size_t i) { return &v_[i]; }
    const T* operator[](size_t i) const { return &v_[i]; }
    size_t size() const { return v_.size(); }
    void swap(Vec& o) { v_.swap(o.v_); }

private:
    std::vector<T> v_;
};

struct Acb {
    acb_t v;
    Acb() { acb_init(v); }
    Acb(const Acb& o) { acb_init(v); acb_set(v, o.v); }
    Acb& operator=(const Acb& o) { acb_set(v, o.v); return *this; }
    ~Acb() { acb_clear(v); }
};

struct Mag {
    mag_t m;
    Mag() { mag_init(m); }
    ~Mag() { mag_clear(m); }
    Mag(const Mag&) = delete;
};

// ---------------------------------------------------------------- tries

// Words read from the innermost (last) letter outwards: node i stands for the
// word whose letters are on the path from the root, the node's own letter
// outermost. F_i' = F_parent / (t - a_i), F_root = 1.
class Trie {
public:
    struct Node {
        int parent;
        int letter;
    };
    Trie() { nodes_.push_back({-1, -1}); }
    int child(int p, int l) {
        auto key = std::make_pair(p, l);
        auto it = index_.find(key);
        if (it != index_.end()) return it->second;
        int k = (int)nodes_.size();
        nodes_.push_back({p, l});
        index_.emplace(key, k);
        return k;
    }
    size_t size() const { return nodes_.size(); }
    const Node& node(size_t i) const { return nodes_[i]; }

private:
    std::vector<Node> nodes_;
    std::map<std::pair<int, int>, int> index_;
};

// One Taylor step of all nodes from the centre z to z + h. With scaled
// coefficients d_k = c_k h^k:
//   nonzero letter (or z != 0):  d_{k+1} = (d^parent_k - k d_k) h / ((k + 1)(z - a)),
//   zero letter at z = 0:        d_k = d^parent_k / k,
// from (t - a) F' = F_parent. With rho = min |z - a| over the singular letters
// and beta = max(1, max |F(z)|), induction on the recurrence gives
// |c_k| <= beta rho^-k for every node, so the tail after K terms is at most
// beta sum_{k >= K} q^k with q = |h| / rho.
template <class T>
void taylor_step(const Trie& tr, Vec<T>& V, const Vec<T>& A, const std::vector<char>& zero, const T* z, bool z_zero,
                 const T* h, slong wp) {
    using O = Ops<T>;
    size_t M = tr.size(), L = A.size();
    std::vector<char> used(L, 0);
    for (size_t i = 1; i < M; ++i) used[tr.node(i).letter] = 1;
    Vec<T> w(L), diff(1);
    Mag rho, q, hm, m, beta, tail;
    mag_inf(rho.m);
    for (size_t l = 0; l < L; ++l) {
        if (!used[l] || (z_zero && zero[l])) continue;
        O::sub(diff[0], z, A[l], wp);
        O::mag_lower(m.m, diff[0]);
        mag_min(rho.m, rho.m, m.m);
        O::div(w[l], h, diff[0], wp);
    }
    O::mag(hm.m, h);
    if (mag_is_inf(rho.m)) mag_zero(q.m);  // only zero letters at z = 0 (cannot happen without trailing zeros)
    else mag_div(q.m, hm.m, rho.m);
    double qd = mag_get_d(q.m);
    if (!(qd < 0.95)) throw Error("InternalError", "E_INTERNAL", "G: a Taylor step leaves the disc of convergence");
    mag_one(beta.m);
    for (size_t i = 1; i < M; ++i) {
        O::mag(m.m, V[i]);
        mag_max(beta.m, beta.m, m.m);
    }
    double lb = std::log2(std::max(mag_get_d(beta.m), 1.0));
    slong K = qd <= 0 ? 1 : (slong)std::ceil((wp + lb + 4 + std::log2(1.0 / (1.0 - qd))) / -std::log2(qd)) + 1;
    K = std::max<slong>(K, 1);
    mag_geom_series(tail.m, q.m, (ulong)K);
    mag_mul(tail.m, tail.m, beta.m);
    Vec<T> Dold(M), Dnew(M), S(M), t(1), wk(L);
    for (size_t i = 0; i < M; ++i) {
        O::set(Dold[i], V[i]);
        O::set(S[i], V[i]);
    }
    for (slong k = 0; k < K; ++k) {
        if ((k & 63) == 63) check_deadline();
        for (size_t l = 0; l < L; ++l)  // h / ((k + 1)(z - a)), once per letter
            if (used[l] && !(z_zero && zero[l])) O::div_ui(wk[l], w[l], (ulong)k + 1, wp);
        O::zero(Dnew[0]);
        for (size_t i = 1; i < M; ++i) {
            const auto& nd = tr.node(i);
            if (z_zero && zero[nd.letter]) {
                O::div_ui(Dnew[i], Dnew[nd.parent], (ulong)k + 1, wp);
            } else {
                if (k == 0) {
                    O::set(t[0], Dold[nd.parent]);
                } else {
                    O::mul_ui(t[0], Dold[i], (ulong)k, wp);
                    O::sub(t[0], Dold[nd.parent], t[0], wp);
                }
                O::mul(Dnew[i], t[0], wk[nd.letter], wp);
            }
            O::add(S[i], S[i], Dnew[i], wp);
        }
        Dold.swap(Dnew);
    }
    for (size_t i = 1; i < M; ++i) {
        O::set(V[i], S[i]);
        O::add_error(V[i], tail.m);
    }
}

// ---------------------------------------------------------------- the path

double to_d(const arb_t x) { return arf_get_d(arb_midref(x), ARF_RND_NEAR); }

std::complex<double> to_cd(const acb_t z) { return {to_d(acb_realref(z)), to_d(acb_imagref(z))}; }

// |a - b| of two midpoints, as a double (computed at pp bits so that close
// points keep their relative accuracy).
double mid_dist(const acb_t a, const acb_t b, slong pp) {
    acb_t d;
    arb_t r;
    acb_init(d);
    arb_init(r);
    acb_sub(d, a, b, pp);
    acb_get_mid(d, d);
    acb_abs(r, d, pp);
    double v = to_d(r);
    acb_clear(d);
    arb_clear(r);
    return v;
}

struct Plan {
    std::vector<Acb> centres;  // c_0 = 0, ..., c_m: Taylor steps c_i -> c_{i+1}
    bool backward = false;     // c_m is near y and the reversed series from y finishes the path
    bool real = false;         // every centre and letter is real
};

// The path from 0 to y: the straight segment, with a small detour around each
// letter that lies on it (or close to it). The detour keeps the letter on the
// side where the straight segment passes it; a letter exactly on the segment
// is passed as for y + i side 0. Between waypoints the path advances in
// steps of at most half the distance to the nearest letter.
Plan plan_path(const std::vector<Acb>& letters, const std::vector<char>& zero, const acb_t y, long y_letter, int side,
               slong pp) {
    const double qmax = 0.5;
    size_t L = letters.size();
    Plan plan;
    Acb ym, u, ubar;
    acb_get_mid(ym.v, y);
    arb_t len;
    arb_init(len);
    acb_abs(len, ym.v, pp);
    double Y = to_d(len);
    acb_div_arb(u.v, ym.v, len, pp);
    acb_get_mid(u.v, u.v);
    acb_conj(ubar.v, u.v);
    arb_clear(len);
    std::complex<double> ud = to_cd(u.v);
    // Singular points other than y: the letters, and 0 (the start).
    auto dist_to_others = [&](size_t l) {
        double r = std::abs(to_cd(letters[l].v));  // to 0
        for (size_t k = 0; k < L; ++k)
            if (k != l && !zero[k]) r = std::min(r, mid_dist(letters[l].v, letters[k].v, pp));
        if ((long)l != y_letter) r = std::min(r, mid_dist(letters[l].v, ym.v, pp));
        return r;
    };
    struct Way {
        double p;
        std::complex<double> rot;  // waypoint in rotated coordinates (y on the positive axis)
    };
    std::vector<Way> ways;
    Acb s;
    arb_t im;
    arb_init(im);
    for (size_t l = 0; l < L; ++l) {
        if (zero[l] || (long)l == y_letter) continue;
        acb_mul(s.v, letters[l].v, ubar.v, pp);
        double p = to_d(acb_realref(s.v)), d = to_d(acb_imagref(s.v));
        double r = dist_to_others(l) / 3;
        if (!(p > 0 && p < Y && std::abs(d) < r / 2)) continue;
        // Which side of the segment is the letter on? Decided on the balls.
        acb_t yb;
        acb_init(yb);
        acb_conj(yb, y);
        acb_mul(yb, yb, letters[l].v, 2 * pp);
        arb_set(im, acb_imagref(yb));
        acb_clear(yb);
        bool path_left;
        if (arb_is_positive(im)) path_left = false;       // letter left of the segment
        else if (arb_is_negative(im)) path_left = true;   // letter right of the segment
        else path_left = ud.real() != 0 ? side * ud.real() > 0 : side > 0;  // on it: y + i side 0
        ways.push_back({p - r, {p - r, 0}});
        ways.push_back({p, {p, d + (path_left ? r : -r)}});
        ways.push_back({p + r, {p + r, 0}});
    }
    arb_clear(im);
    std::sort(ways.begin(), ways.end(), [](const Way& a, const Way& b) { return a.p < b.p; });
    std::vector<Acb> targets;
    for (auto& w : ways) {
        // Rotate back at pp bits (a double product would lose the relative
        // accuracy of small offsets from far-away points).
        Acb t, rot;
        arf_set_d(arb_midref(acb_realref(rot.v)), w.rot.real());
        arf_set_d(arb_midref(acb_imagref(rot.v)), w.rot.imag());
        acb_mul(t.v, rot.v, u.v, pp);
        acb_get_mid(t.v, t.v);
        targets.push_back(t);
    }
    Acb end;
    if (y_letter >= 0) {
        // Stop at half the distance from y to the nearest other letter; the
        // reversed series around y converges with ratio 1/2 there.
        double rho = INFINITY;
        for (size_t l = 0; l < L; ++l)
            if ((long)l != y_letter) rho = std::min(rho, mid_dist(letters[l].v, ym.v, pp));
        if (!std::isfinite(rho)) rho = Y;  // a single letter: G(y, ..., y; y) is caught as divergent upstream
        Acb step;
        acb_mul_2exp_si(step.v, u.v, -1);
        Acb rr;
        arf_set_d(arb_midref(acb_realref(rr.v)), rho);
        acb_mul(step.v, step.v, rr.v, pp);
        acb_sub(end.v, ym.v, step.v, pp);
        acb_get_mid(end.v, end.v);
        plan.backward = true;
    } else {
        acb_set(end.v, y);
    }
    targets.push_back(end);
    // Adaptive steps.
    Acb z, d;
    plan.centres.push_back(z);  // 0
    bool at_zero = true;
    long guard = 0;
    for (size_t ti = 0; ti < targets.size(); ++ti) {
        const acb_struct* w = targets[ti].v;
        for (;;) {
            if (++guard > 20000) throw NumericalPrecisionError("G: the path needs too many steps (letters too close)");
            double rho = INFINITY;
            for (size_t l = 0; l < L; ++l) {
                if (at_zero && zero[l]) continue;
                rho = std::min(rho, mid_dist(z.v, letters[l].v, pp));
            }
            double dist = mid_dist(w, z.v, pp);
            if (dist <= qmax * rho) {
                acb_set(z.v, w);
                plan.centres.push_back(z);
                at_zero = false;
                break;
            }
            if (!(rho > 0)) throw NumericalPrecisionError("G: the path runs into a letter");
            acb_sub(d.v, w, z.v, pp);
            acb_get_mid(d.v, d.v);
            Acb f;
            arf_set_d(arb_midref(acb_realref(f.v)), qmax * rho / dist);
            acb_mul(d.v, d.v, f.v, pp);
            acb_add(z.v, z.v, d.v, pp);
            acb_get_mid(z.v, z.v);
            plan.centres.push_back(z);
            at_zero = false;
        }
    }
    plan.real = acb_is_real(y);
    for (auto& c : plan.centres) plan.real = plan.real && arb_is_zero(acb_imagref(c.v));
    for (size_t l = 0; l < L; ++l) plan.real = plan.real && arb_is_zero(acb_imagref(letters[l].v));
    return plan;
}

// G of zero-free words (no trailing zero letter, first letter != y) at y.
template <class T>
void eval_words(acb_ptr out, const std::vector<std::vector<int>>& words, const std::vector<Acb>& letters,
                const std::vector<char>& zero, const Plan& plan, const acb_t y, long y_letter, slong wp) {
    using O = Ops<T>;
    size_t L = letters.size();
    Trie fwd, bwd;
    std::vector<std::vector<int>> fnode(words.size()), bnode(words.size());
    for (size_t w = 0; w < words.size(); ++w) {
        const auto& a = words[w];
        size_t n = a.size();
        fnode[w].assign(n + 1, 0);
        int node = 0;
        for (size_t j = n; j-- > 0;) fnode[w][j] = node = fwd.child(node, a[j]);
        if (plan.backward) {
            bnode[w].assign(n + 1, 0);
            node = 0;
            for (size_t j = 0; j < n; ++j) bnode[w][j + 1] = node = bwd.child(node, a[j]);
        }
    }
    Vec<T> A(L);
    for (size_t l = 0; l < L; ++l) O::from_acb(A[l], letters[l].v);
    Vec<T> V(fwd.size());
    O::one(V[0]);
    for (size_t i = 1; i < fwd.size(); ++i) O::zero(V[i]);
    Vec<T> z(1), h(1), tmp(1);
    for (size_t c = 0; c + 1 < plan.centres.size(); ++c) {
        O::from_acb(z[0], plan.centres[c].v);
        O::from_acb(tmp[0], plan.centres[c + 1].v);
        O::sub(h[0], tmp[0], z[0], wp);
        taylor_step<T>(fwd, V, A, zero, z[0], c == 0, h[0], wp);
    }
    Vec<T> B(plan.backward ? bwd.size() : 0);
    if (plan.backward) {
        // B = G(a_j - y, ..., a_1 - y; c_m - y), the reversed prefixes around y.
        Vec<T> C(L), yv(1);
        O::from_acb(yv[0], y);
        std::vector<char> bzero(L, 0);
        for (size_t l = 0; l < L; ++l) {
            O::sub(C[l], A[l], yv[0], wp);
            if ((long)l == y_letter) { O::zero(C[l]); bzero[l] = 1; }
        }
        O::one(B[0]);
        for (size_t i = 1; i < bwd.size(); ++i) O::zero(B[i]);
        O::from_acb(tmp[0], plan.centres.back().v);
        O::sub(h[0], tmp[0], yv[0], wp);
        O::zero(z[0]);
        taylor_step<T>(bwd, B, C, bzero, z[0], true, h[0], wp);
    }
    for (size_t w = 0; w < words.size(); ++w) {
        if (!plan.backward) {
            O::to_acb(out + w, V[fnode[w][0]]);
            continue;
        }
        // Chen: G(a; y) = sum_j G(a_{j+1}..a_n; c) (-1)^j G(a_j - y, ..., a_1 - y; c - y).
        size_t n = words[w].size();
        Vec<T> acc(1), t(1);
        O::zero(acc[0]);
        for (size_t j = 0; j <= n; ++j) {
            O::mul(t[0], V[fnode[w][j]], B[bnode[w][j]], wp);
            if (j % 2) O::sub(acc[0], acc[0], t[0], wp);
            else O::add(acc[0], acc[0], t[0], wp);
        }
        O::to_acb(out + w, acc[0]);
    }
}

bool exactly_si(const acb_t a, slong v) { return acb_is_real(a) && arb_equal_si(acb_realref(a), v); }

// log y, with y on the negative real axis read as y + i side 0.
void log_side(acb_t r, const acb_t y, int side, slong wp) {
    if (arb_contains_zero(acb_imagref(y)) && arb_is_negative(acb_realref(y))) {
        acb_t t;
        acb_init(t);
        acb_neg(t, y);
        arb_zero(acb_imagref(t));
        acb_log(r, t, wp);  // log |y|
        arb_const_pi(acb_imagref(r), wp);
        if (side < 0) arb_neg(acb_imagref(r), acb_imagref(r));
        acb_clear(t);
        return;
    }
    acb_log(r, y, wp);
}

// All words at a fixed working precision. Balls are correct; an ambiguous
// configuration (y or letters that overlap without being identified) gives
// indeterminate balls, so the caller retries with more precision.
void mpl_fixed(acb_ptr out, const std::vector<std::vector<int>>& words, acb_srcptr letter_vals, slong nletters,
               const acb_t y, long y_letter, slong wp, int side) {
    size_t L = (size_t)nletters;
    std::vector<Acb> letters(L);
    std::vector<char> zero(L, 0);
    int zero_id = -1;
    for (size_t l = 0; l < L; ++l) {
        acb_set(letters[l].v, letter_vals + l);
        zero[l] = acb_is_zero(letter_vals + l);
        if (zero[l] && zero_id < 0) zero_id = (int)l;
    }
    // Normalise duplicate zero letters to one id.
    std::vector<std::vector<int>> W = words;
    for (auto& w : W)
        for (int& a : w) {
            if (a < 0 || a >= (int)L) throw UnsupportedDomainError("G: letter index out of range");
            if (zero[a]) a = zero_id;
        }
    bool ambiguous = false;
    for (size_t l = 0; l < L; ++l) {
        for (size_t k = l + 1; k < L; ++k)
            if (!(zero[l] && zero[k]) && acb_overlaps(letters[l].v, letters[k].v)) ambiguous = true;
        if ((long)l != y_letter && acb_overlaps(letters[l].v, y)) ambiguous = true;
    }
    bool y_zero = acb_is_zero(y) || (y_letter >= 0 && zero[y_letter]);
    if (!y_zero && acb_contains_zero(y)) ambiguous = true;
    Acb logy;
    if (!y_zero) log_side(logy.v, y, side, wp);
    bool y_one = acb_is_one(y);
    // Expand trailing zeros; collect the zero-free words.
    std::map<std::vector<int>, size_t> index;
    std::vector<std::vector<int>> plain;
    struct Term {
        size_t power;
        size_t word;
        long coeff;
    };
    std::vector<std::vector<Term>> terms(W.size());
    std::vector<char> all_zero(W.size(), 0);
    for (size_t w = 0; w < W.size(); ++w) {
        const auto& a = W[w];
        if (a.empty()) continue;
        bool az = std::all_of(a.begin(), a.end(), [&](int c) { return zero[c]; });
        if (az) {
            if (y_zero) throw UnsupportedDomainError("G: G(0, ..., 0; 0) diverges");
            all_zero[w] = 1;
            continue;
        }
        if (y_zero) continue;  // G(w; 0) = 0
        auto ex = trailing(a, zero_id);
        for (size_t i = 0; i < ex.size(); ++i) {
            if (i > 0 && y_one) break;  // log 1 = 0
            for (auto& [v, c] : ex[i]) {
                if (y_letter >= 0 && v[0] == y_letter)
                    throw UnsupportedDomainError("G: the word diverges (its first letter equals the argument)");
                auto it = index.find(v);
                if (it == index.end()) {
                    it = index.emplace(v, plain.size()).first;
                    plain.push_back(v);
                }
                terms[w].push_back({i, it->second, c});
            }
        }
    }
    acb_ptr vals = _acb_vec_init((slong)plain.size());
    if (!plain.empty() && !ambiguous) {
        // MZVs and Euler sums go to the fixed-point kernel.
        bool euler = y_one;
        for (size_t l = 0; l < L && euler; ++l)
            euler = zero[l] || exactly_si(letters[l].v, 1) || exactly_si(letters[l].v, -1);
        if (euler) {
            std::vector<SignedWord> sw(plain.size());
            std::vector<int> sg(plain.size());
            for (size_t i = 0; i < plain.size(); ++i) {
                std::vector<int> a;
                for (int c : plain[i]) a.push_back(zero[c] ? 0 : exactly_si(letters[c].v, 1) ? 1 : -1);
                letters_to_mzv(a, sw[i], sg[i]);
            }
            arb_ptr r = _arb_vec_init((slong)plain.size());
            mzv_batch(r, sw, wp);
            for (size_t i = 0; i < plain.size(); ++i) {
                acb_set_arb(vals + i, r + i);
                if (sg[i] < 0) acb_neg(vals + i, vals + i);
            }
            _arb_vec_clear(r, (slong)plain.size());
        } else {
            // Plan with enough bits to resolve the inputs (x = 1 - 10^-40 needs ~140).
            slong pp = std::max<slong>({128, wp, acb_bits(y) + 32});
            for (size_t l = 0; l < L; ++l) pp = std::max<slong>(pp, acb_bits(letters[l].v) + 32);
            Plan plan = plan_path(letters, zero, y, y_letter, side, pp);
            if (plan.real) eval_words<arb_struct>(vals, plain, letters, zero, plan, y, y_letter, wp);
            else eval_words<acb_struct>(vals, plain, letters, zero, plan, y, y_letter, wp);
        }
    }
    Acb t, p;
    for (size_t w = 0; w < W.size(); ++w) {
        const auto& a = W[w];
        if (a.empty()) { acb_one(out + w); continue; }
        if (all_zero[w]) {  // log(y)^n / n!
            acb_pow_ui(out + w, logy.v, a.size(), wp);
            arb_t f;
            arb_init(f);
            arb_fac_ui(f, a.size(), wp);
            acb_div_arb(out + w, out + w, f, wp);
            arb_clear(f);
            continue;
        }
        if (y_zero) { acb_zero(out + w); continue; }
        if (ambiguous) { acb_indeterminate(out + w); continue; }
        acb_zero(out + w);
        for (auto& tm : terms[w]) {
            acb_mul_si(t.v, vals + tm.word, tm.coeff, wp);
            if (tm.power > 0) {
                acb_pow_ui(p.v, logy.v, tm.power, wp);
                acb_mul(t.v, t.v, p.v, wp);
                arb_t f;
                arb_init(f);
                arb_fac_ui(f, tm.power, wp);
                acb_div_arb(t.v, t.v, f, wp);
                arb_clear(f);
            }
            acb_add(out + w, out + w, t.v, wp);
        }
    }
    _acb_vec_clear(vals, (slong)plain.size());
}

}  // namespace

void mpl_batch(acb_ptr out, const std::vector<std::vector<int>>& words, acb_srcptr letters, slong nletters,
               const acb_t y, long y_letter, slong prec, int side) {
    WOLFSYMB_CITE("VollingaWeinzierl2005");
    if (prec < 2) prec = 2;
    if (side != 1 && side != -1) throw UnsupportedDomainError("G: side must be +1 or -1");
    size_t maxlen = 1;
    for (auto& w : words) maxlen = std::max(maxlen, w.size());
    if (maxlen > 64) throw UnsupportedDomainError("G: words longer than 64 letters are not supported");
    std::vector<size_t> pending(words.size());
    for (size_t i = 0; i < words.size(); ++i) pending[i] = i;
    slong wp = prec + 24 + 2 * (slong)maxlen;
    // An item is retried only while its accuracy improves: with inexact
    // inputs (balls for x, y or the letters) the accuracy is limited by the
    // input radii, and only the caller can raise those.
    std::vector<slong> last(words.size(), -ARF_PREC_EXACT);
    for (int attempt = 0; !pending.empty(); ++attempt, wp = 2 * wp) {
        if (attempt > 7) {  // leave the inaccurate balls (still correct) to the caller
            break;
        }
        std::vector<std::vector<int>> batch;
        for (size_t i : pending) batch.push_back(words[i]);
        acb_ptr r = _acb_vec_init((slong)batch.size());
        mpl_fixed(r, batch, letters, nletters, y, y_letter, wp, side);
        std::vector<size_t> again;
        for (size_t k = 0; k < pending.size(); ++k) {
            size_t i = pending[k];
            acb_set_round(out + i, r + k, prec + 4);
            if (!(acb_is_exact(r + k) || acb_rel_accuracy_bits(r + k) >= prec)) {
                // A value that is (numerically) zero cannot reach relative accuracy.
                mag_t m;
                mag_init(m);
                acb_get_mag(m, r + k);
                bool tiny = acb_is_finite(r + k) && mag_cmp_2exp_si(m, -prec - 16) < 0;
                mag_clear(m);
                slong acc = acb_rel_accuracy_bits(r + k);
                if (!tiny && acc > last[i] + 8) again.push_back(i);
                last[i] = acc;
            }
        }
        _acb_vec_clear(r, (slong)batch.size());
        pending.swap(again);
    }
}

void hpl_batch(acb_ptr out, const std::vector<std::vector<int>>& words, const acb_t x, slong prec, int side) {
    WOLFSYMB_CITE("RemiddiVermaseren2000");
    WOLFSYMB_CITE("VollingaWeinzierl2005");
    if (exactly_si(x, -1)) {
        // H(a; -1) = (-1)^{#nonzero} H(-a; 1) without trailing zeros: Euler
        // sums through the MZV kernel; the other words take the path.
        std::vector<std::vector<int>> flip, rest;
        std::vector<size_t> fi, ri;
        for (size_t w = 0; w < words.size(); ++w) {
            std::vector<int> a = hpl_a_notation(words[w]);
            if (!a.empty() && a.back() != 0) {
                for (int& c : a) c = -c;
                flip.push_back(a);
                fi.push_back(w);
            } else {
                rest.push_back(a);
                ri.push_back(w);
            }
        }
        if (!flip.empty()) {
            acb_ptr r = _acb_vec_init((slong)flip.size());
            acb_t one;
            acb_init(one);
            acb_one(one);
            try {
                hpl_batch(r, flip, one, prec, side);
            } catch (...) {
                acb_clear(one);
                _acb_vec_clear(r, (slong)flip.size());
                throw;
            }
            for (size_t k = 0; k < flip.size(); ++k) {
                long nz = 0;
                for (int c : flip[k]) nz += c != 0;
                if (nz % 2) acb_neg(r + k, r + k);
                acb_swap(out + fi[k], r + k);
            }
            acb_clear(one);
            _acb_vec_clear(r, (slong)flip.size());
        }
        if (rest.empty()) return;
        if (!flip.empty()) {
            acb_ptr r = _acb_vec_init((slong)rest.size());
            try {
                hpl_batch(r, rest, x, prec, side);  // all with trailing zeros: no further split
            } catch (...) {
                _acb_vec_clear(r, (slong)rest.size());
                throw;
            }
            for (size_t k = 0; k < rest.size(); ++k) acb_swap(out + ri[k], r + k);
            _acb_vec_clear(r, (slong)rest.size());
            return;
        }
    }
    // H(a; x) = (-1)^{#(a_j = 1)} G(a; x), letters {0, 1, -1}.
    acb_ptr lt = _acb_vec_init(3);
    acb_zero(lt + 0);
    acb_set_si(lt + 1, 1);
    acb_set_si(lt + 2, -1);
    std::vector<std::vector<int>> W(words.size());
    std::vector<int> sign(words.size(), 1);
    for (size_t w = 0; w < words.size(); ++w) {
        for (int c : hpl_a_notation(words[w])) {
            if (c == 1) sign[w] = -sign[w];
            W[w].push_back(c == 0 ? 0 : c == 1 ? 1 : 2);
        }
    }
    long yl = exactly_si(x, 1) ? 1 : exactly_si(x, -1) ? 2 : acb_is_zero(x) ? 0 : -1;
    mpl_batch(out, W, lt, 3, x, yl, prec, side);
    for (size_t w = 0; w < words.size(); ++w)
        if (sign[w] < 0) acb_neg(out + w, out + w);
    _acb_vec_clear(lt, 3);
}

void hpl(acb_t out, const std::vector<int>& a, const acb_t x, slong prec, int side) {
    WOLFSYMB_CITE("RemiddiVermaseren2000");
    WOLFSYMB_CITE("VollingaWeinzierl2005");
    hpl_batch(out, {a}, x, prec, side);
}

}  // namespace polylog
}  // namespace wolfsymb
