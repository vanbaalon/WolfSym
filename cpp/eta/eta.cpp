#include "eta/eta.hpp"

#include <algorithm>
#include <functional>

#include <flint/acb_hypgeom.h>
#include <flint/arith.h>

#include "core/deadline.hpp"
#include "expr/ops.hpp"
#include "poly/poly.hpp"
#include "series/series.hpp"

namespace wolfsymb {

// ---------------------------------------------------------------- words

namespace {

std::mutex& words_mu() {
    static std::mutex m;
    return m;
}

Num bernoulli(long n) {
    fmpq_t b;
    fmpq_init(b);
    arith_bernoulli_number(b, (ulong)n);
    Num v = Num::take_real(b);
    fmpq_clear(b);
    return v;
}

Num binomial(long n, long k) {
    if (k < 0 || k > n) return Num(0);
    fmpz_t r;
    fmpz_init(r);
    fmpz_bin_uiui(r, (ulong)n, (ulong)k);
    Num v(r);
    fmpz_clear(r);
    return v;
}

Num factorial_num(long n) {
    fmpz_t r;
    fmpz_init(r);
    fmpz_fac_ui(r, (ulong)n);
    Num v(r);
    fmpz_clear(r);
    return v;
}

Num i_pow(long k) {  // i^k
    switch (((k % 4) + 4) % 4) {
        case 0: return Num(1);
        case 1: return Num::imaginary_unit();
        case 2: return Num(-1);
        default: return -Num::imaginary_unit();
    }
}

}  // namespace

int eta_index(int letter) { return letter < 0 ? -letter : letter; }
int eta_twist(const EtaWord& w) {
    int z = 1;
    for (int x : w)
        if (x < 0) z = -z;
    return z;
}

namespace {

int letter(int index, int twist) { return twist < 0 ? -index : index; }

void check_convergent(const EtaWord& w, const char* what) {
    if (!w.empty() && w[0] == 1)
        throw UnsupportedDomainError(std::string(what) + ": the word (1, ...) diverges (its regularised " +
                                     "expansion is not provided)");
}

}  // namespace

long eta_weight(const EtaWord& w) {
    long s = 0;
    for (int x : w) s += eta_index(x);
    return s;
}

std::vector<std::pair<EtaWord, long>> stuffle(const EtaWord& a, const EtaWord& b) {
    // (a1 A) * (b1 B) = a1 (A * b) + b1 (a * B) + (a1 + b1)(A * B), memoised;
    // for twisted letters the indices add and the twists multiply.
    static std::map<std::pair<EtaWord, EtaWord>, std::vector<std::pair<EtaWord, long>>> cache;
    if (a.empty()) return {{b, 1}};
    if (b.empty()) return {{a, 1}};
    auto key = a < b ? std::make_pair(a, b) : std::make_pair(b, a);  // the product is commutative
    {
        std::lock_guard<std::mutex> lock(words_mu());
        auto it = cache.find(key);
        if (it != cache.end()) return it->second;
    }
    std::map<EtaWord, long> acc;
    EtaWord A(a.begin() + 1, a.end()), B(b.begin() + 1, b.end());
    auto prepend = [&](int letter, const std::vector<std::pair<EtaWord, long>>& part) {
        for (auto& [w, n] : part) {
            EtaWord x;
            x.reserve(w.size() + 1);
            x.push_back(letter);
            x.insert(x.end(), w.begin(), w.end());
            acc[x] += n;
        }
    };
    prepend(a[0], stuffle(A, b));
    prepend(b[0], stuffle(a, B));
    prepend(letter(eta_index(a[0]) + eta_index(b[0]), (a[0] < 0) == (b[0] < 0) ? 1 : -1), stuffle(A, B));
    std::vector<std::pair<EtaWord, long>> out(acc.begin(), acc.end());
    std::lock_guard<std::mutex> lock(words_mu());
    cache.emplace(key, out);
    return out;
}

std::vector<std::map<EtaWord, Num>> eta_regularize(const EtaWord& w) {
    static std::map<EtaWord, std::vector<std::map<EtaWord, Num>>> cache;
    if (w.empty() || w[0] != 1) return {{{w, Num(1)}}};
    {
        std::lock_guard<std::mutex> lock(words_mu());
        auto it = cache.find(w);
        if (it != cache.end()) return it->second;
    }
    size_t j = 0;
    while (j < w.size() && w[j] == 1) ++j;
    EtaWord x(w.begin() + 1, w.end());
    std::vector<std::map<EtaWord, Num>> out(j + 1);
    auto px = eta_regularize(x);  // η_1 * P_x
    for (size_t k = 0; k < px.size(); ++k)
        for (auto& [y, v] : px[k]) out[k + 1][y] += v;
    for (auto& [y, n] : stuffle(EtaWord{1}, x)) {
        if (y == w) continue;  // its j copies are the left-hand side
        auto py = eta_regularize(y);
        if (py.size() > out.size()) out.resize(py.size());
        for (size_t k = 0; k < py.size(); ++k)
            for (auto& [z, v] : py[k]) out[k][z] += -(Num(n) * v);
    }
    for (auto& m : out)
        for (auto it = m.begin(); it != m.end();) {
            it->second = it->second / Num((long)j);
            it = it->second.is_zero() ? m.erase(it) : std::next(it);
        }
    std::lock_guard<std::mutex> lock(words_mu());
    cache.emplace(w, out);
    return out;
}

EtaWord eta_indices(const Expr& e, size_t first) {
    auto& c = as<CallNode>(e);
    EtaWord w;
    for (size_t i = first; i < c.args.size(); ++i) {
        const Expr& s = c.args[i];
        if (!is_integer_number(s) || !num_of(s).fits_si() || num_of(s).get_si() == 0 ||
            std::labs(num_of(s).get_si()) > (1 << 20))
            throw UnsupportedDomainError("eta: the indices must be nonzero integers (negative = twist -1)");
        w.push_back((int)num_of(s).get_si());
    }
    return w;
}

Expr eta_call(const Expr& arg, const EtaWord& w) {
    Context* ctx = arg.ctx();
    if (w.empty()) return ctx->one();
    std::vector<Expr> a{arg};
    for (int s : w) a.push_back(integer(ctx, s));
    return call(ctx->function("eta", -1), a, ctx);
}

Expr mzv_expr(Context* ctx, const EtaWord& w) {
    if (w.empty()) return ctx->one();
    check_convergent(w, "zeta");
    std::vector<Expr> a;
    for (int s : w) a.push_back(integer(ctx, s));
    if (w.size() == 1 && w[0] > 0) return call(ctx->builtin(Builtin::Zeta), a, ctx);
    return call(ctx->function("mzv", -1), a, ctx);
}

// For V = (W, s) with twists Z_W, Z_V = Z_W z_s the shift relation reads
//   G(v) - Z_V G(v + i) = f(v),  G = η_V,  f = Z_W v^-|s| η_W(v + i).
// On series in 1/v, with D = i∂, (i∂)^-1 v^-m = i v^(1-m)/(m - 1) and
// D^j v^-m = (-i)^j m(m+1)...(m+j-1) v^(-m-j):
//   Z_V = 1:  G = -[(i∂)^-1 f - f/2 + sum_k B_2k/(2k)! D^(2k-1) f]  (Euler–Maclaurin);
//   Z_V = -1: G = (1 + e^D)^-1 f = sum_k c_k D^k f  (Boole), 1/(1 + e^t) = sum_k c_k t^k.
std::vector<Num> eta_asymptotic(const EtaWord& w, long count) {
    static std::map<EtaWord, std::vector<Num>> cache;
    if (w.empty()) {
        std::vector<Num> one(std::max<long>(count, 1), Num(0));
        one[0] = Num(1);
        return one;
    }
    check_convergent(w, "eta: large-argument expansion");
    long have = 0;
    {
        std::lock_guard<std::mutex> lock(words_mu());
        auto it = cache.find(w);
        if (it != cache.end()) {
            have = (long)it->second.size();
            if (have >= count) return std::vector<Num>(it->second.begin(), it->second.begin() + count);
        }
    }
    long N = std::max({count, 2 * have, 16L});
    EtaWord prefix(w.begin(), w.end() - 1);
    long s = eta_index(w.back());
    const int zw = eta_twist(prefix), zv = eta_twist(w);
    // g = η_prefix(v), h = η_prefix(v + i), f = Z_W v^-s h; indices 0 .. N+1.
    std::vector<Num> g = eta_asymptotic(prefix, N + 2);
    std::vector<Num> h(N + 2, Num(0));
    h[0] = g[0];
    for (long m = 1; m < N + 2; ++m) {
        if (g[m].is_zero()) continue;
        for (long j = 0; m + j < N + 2; ++j) {  // (v + i)^-m = sum_j (-1)^j C(m+j-1, j) i^j v^(-m-j)
            check_deadline();
            Num t = binomial(m + j - 1, j) * i_pow(j) * g[m];
            if (j % 2) t = -t;
            h[m + j] += t;
        }
    }
    std::vector<Num> f(N + 2, Num(0));
    for (long n = s; n < N + 2; ++n) f[n] = zw < 0 ? -h[n - s] : h[n - s];
    std::vector<Num> out(N, Num(0));
    const Num I = Num::imaginary_unit();
    if (zv < 0) {
        std::vector<Num> c(N, Num(0)), e(N + 1, Num(0));  // c = 1/(1 + e^t) by series inversion
        for (long k = 0; k <= N; ++k) e[k] = (k == 0 ? Num(2) : Num(1) / factorial_num(k));
        for (long k = 0; k < N; ++k) {
            Num acc = k == 0 ? Num(1) : Num(0);
            for (long j = 1; j <= k; ++j) acc += -(e[j] * c[k - j]);
            c[k] = acc / e[0];
        }
        for (long m = 1; m < N; ++m) {
            if (f[m].is_zero()) continue;
            Num rising(1);
            for (long k = 0; m + k < N; ++k) {
                check_deadline();
                if (k > 0) rising *= Num(m + k - 1);
                if (!c[k].is_zero()) out[m + k] += c[k] * rising * i_pow(-k) * f[m];
            }
        }
        std::lock_guard<std::mutex> lock(words_mu());
        auto& slot = cache[w];
        if ((long)slot.size() < N) slot = out;
        return std::vector<Num>(slot.begin(), slot.begin() + count);
    }
    if (!f[0].is_zero() || !f[1].is_zero()) throw UnsupportedDomainError("eta: divergent word in the large-argument expansion");
    for (long n = 1; n < N; ++n) out[n] = -(I * f[n + 1] / Num(n)) + f[n] / Num(2);
    for (long k = 1; 2 * k + 1 < N; ++k) {
        long j = 2 * k - 1;
        Num c = bernoulli(2 * k) / factorial_num(2 * k) * i_pow(-j);  // (-i)^j = i^-j
        for (long m = 2; m + j < N; ++m) {
            if (f[m].is_zero()) continue;
            Num rising(1);
            for (long t = 0; t < j; ++t) rising *= Num(m + t);
            out[m + j] += -(c * rising * f[m]);
        }
    }
    std::lock_guard<std::mutex> lock(words_mu());
    auto& slot = cache[w];
    if ((long)slot.size() < N) slot = out;
    return std::vector<Num>(slot.begin(), slot.begin() + count);
}

Expr eta_value_at_lattice(Context* ctx, const EtaWord& w, long m) {
    if (m < 1) throw UnsupportedDomainError("eta: the word has a pole at this point");
    check_convergent(w, "eta");
    // η_W(x + i) = Z_W η_W(x) - z_k x^-|s_k| η_{W'}(x + i)  (twists Z_W = prod z_j);
    // η_W(i) = Z_W i^-|W| ζ_W with alternating slots for twisted letters.
    std::map<std::pair<EtaWord, long>, Expr> memo;
    std::function<Expr(const EtaWord&, long)> val = [&](const EtaWord& W, long mm) -> Expr {
        if (W.empty()) return ctx->one();
        if (mm == 1) return mul(number(ctx, i_pow(-eta_weight(W)) * Num(eta_twist(W))), mzv_expr(ctx, W));
        auto key = std::make_pair(W, mm);
        auto it = memo.find(key);
        if (it != memo.end()) return it->second;
        Num x = Num::imaginary_unit() * Num(mm - 1);
        EtaWord pre(W.begin(), W.end() - 1);
        Num c = x.pow_si(-eta_index(W.back()));
        if (W.back() > 0) c = -c;  // -z_k
        Expr r = add(mul(integer(ctx, eta_twist(W)), val(W, mm - 1)), mul(number(ctx, c), val(pre, mm)));
        memo.emplace(key, r);
        return r;
    };
    return val(w, m);
}

Expr eta_taylor_coeff(Context* ctx, const EtaWord& w, const Expr& a0, long n) {
    // (1/n!) d^n η_w = (-1)^n sum over compositions n = n1 + ... + nk of prod_j C(s_j + n_j - 1, n_j) η_{s + n}.
    long lattice = 0;
    if (is_number(a0) && fmpq_is_zero(num_of(a0).re()) && fmpz_is_one(fmpq_denref(num_of(a0).im())) &&
        fmpz_fits_si(fmpq_numref(num_of(a0).im())) && (w.empty() || w[0] != 1))
        lattice = fmpz_get_si(fmpq_numref(num_of(a0).im()));
    if (w.empty()) return n == 0 ? ctx->one() : ctx->zero();
    std::vector<Expr> parts;
    EtaWord cur = w;
    std::function<void(size_t, long, Num)> rec = [&](size_t j, long left, Num c) {
        if (j + 1 == w.size()) {  // the last index takes what is left
            cur[j] = letter(eta_index(w[j]) + (int)left, w[j]);
            c *= binomial(eta_index(w[j]) + left - 1, left);
            Expr v = lattice >= 1 ? eta_value_at_lattice(ctx, cur, lattice) : eta_call(a0, cur);
            parts.push_back(mul(number(ctx, c), v));
            return;
        }
        for (long t = 0; t <= left; ++t) {
            cur[j] = letter(eta_index(w[j]) + (int)t, w[j]);
            rec(j + 1, left - t, c * binomial(eta_index(w[j]) + t - 1, t));
        }
    };
    rec(0, n, n % 2 ? Num(-1) : Num(1));
    return add(ctx, parts);
}

void eta_acb(acb_t out, const EtaWord& w, const acb_t u, slong prec) {
    if (w.empty()) { acb_one(out); return; }
    slong wp = prec + 30;
    if (w[0] == 1) {  // polynomial in η_1(u) = i ψ(-iu) with convergent coefficients
        auto parts = eta_regularize(w);
        acb_t e1, pw, t, c, acc;
        acb_init(e1); acb_init(pw); acb_init(t); acb_init(c); acb_init(acc);
        acb_mul_onei(t, u);
        acb_neg(t, t);
        acb_digamma(e1, t, wp);
        acb_mul_onei(e1, e1);
        acb_zero(acc);
        acb_one(pw);
        for (size_t k = 0; k < parts.size(); ++k) {
            for (auto& [y, v] : parts[k]) {
                eta_acb(t, y, u, wp);
                arb_set_fmpq(acb_realref(c), v.re(), wp);
                arb_set_fmpq(acb_imagref(c), v.im(), wp);
                acb_mul(t, t, c, wp);
                acb_mul(t, t, pw, wp);
                acb_add(acc, acc, t, wp);
            }
            acb_mul(pw, pw, e1, wp);
        }
        acb_set_round(out, acc, prec);
        acb_clear(e1); acb_clear(pw); acb_clear(t); acb_clear(c); acb_clear(acc);
        return;
    }
    if (w.size() == 1 && w[0] > 0) {  // η_s(u) = i^-s ζ(s, -iu)
        acb_t s, a, c;
        acb_init(s); acb_init(a); acb_init(c);
        acb_set_si(s, w[0]);
        acb_mul_onei(a, u);
        acb_neg(a, a);
        acb_hurwitz_zeta(out, s, a, wp);
        Num ip = i_pow(-w[0]);
        arb_set_fmpq(acb_realref(c), ip.re(), wp);
        arb_set_fmpq(acb_imagref(c), ip.im(), wp);
        acb_mul(out, out, c, prec);
        acb_clear(s); acb_clear(a); acb_clear(c);
        return;
    }
    double digits = (double)prec * 0.30103;
    double im = arf_get_d(arb_midref(acb_imagref(u)), ARF_RND_NEAR);
    long N = (long)(digits / 2.5) + 10 + (im < 0 ? (long)(-im) + 1 : 0);
    long K = (long)(1.2 * digits) + 10;
    size_t k = w.size();
    std::vector<acb_struct> T(k + 1);
    for (auto& t : T) acb_init(&t);
    acb_t v, x, p, c, term;
    acb_init(v); acb_init(x); acb_init(p); acb_init(c); acb_init(term);
    // T_j = η_{w[0..j]}(u + i N) from the asymptotic series.
    acb_set(v, u);
    arb_add_si(acb_imagref(v), acb_imagref(v), N, wp);
    acb_inv(x, v, wp);
    acb_one(&T[0]);
    for (size_t j = 1; j <= k; ++j) {
        std::vector<Num> e = eta_asymptotic(EtaWord(w.begin(), w.begin() + j), K);
        acb_zero(&T[j]);
        acb_one(p);
        mag_t err;
        mag_init(err);
        for (long m = 0; m < K; ++m) {
            if (!e[m].is_zero()) {
                arb_set_fmpq(acb_realref(c), e[m].re(), wp);
                arb_set_fmpq(acb_imagref(c), e[m].im(), wp);
                acb_mul(term, c, p, wp);
                acb_add(&T[j], &T[j], term, wp);
                acb_get_mag(err, term);  // the last nonzero term estimates the truncation error
            }
            acb_mul(p, p, x, wp);
        }
        acb_add_error_mag(&T[j], err);
        mag_clear(err);
    }
    // Backwards, with Z_j the product of the first j twists:
    //   η_{w[0..j]}(u + i n) = Z_j η_{w[0..j]}(u + i(n+1)) + Z_{j-1} (u + i n)^-|s_j| η_{w[0..j-1]}(u + i(n+1)).
    std::vector<int> Z(k + 1, 1);
    for (size_t j = 1; j <= k; ++j) Z[j] = w[j - 1] < 0 ? -Z[j - 1] : Z[j - 1];
    for (long n = N - 1; n >= 0; --n) {
        check_deadline();
        acb_set(x, u);
        arb_add_si(acb_imagref(x), acb_imagref(x), n, wp);
        for (size_t j = k; j >= 1; --j) {
            acb_pow_si(p, x, -eta_index(w[j - 1]), wp);
            acb_mul(p, p, &T[j - 1], wp);
            if (Z[j - 1] < 0) acb_neg(p, p);
            if (Z[j] < 0) acb_neg(&T[j], &T[j]);
            acb_add(&T[j], &T[j], p, wp);
        }
    }
    acb_set_round(out, &T[k], prec);
    for (auto& t : T) acb_clear(&t);
    acb_clear(v); acb_clear(x); acb_clear(p); acb_clear(c); acb_clear(term);
}

// ---------------------------------------------------------------- the algebra

namespace {

bool contains_eta(const Expr& e, ExprMap<bool>& memo) {
    auto it = memo.find(e);
    if (it != memo.end()) return it->second;
    bool r = e.kind() == Kind::Call && as<CallNode>(e).head->name == "eta" && !as<CallNode>(e).head->is_derivative();
    if (!r)
        for (const Expr& k : children(e))
            if (contains_eta(k, memo)) { r = true; break; }
    memo.emplace(e, r);
    return r;
}

// Coefficients of a polynomial in u: result[k] multiplies u^k.
std::vector<Expr> poly_coeffs(const Expr& p, const Expr& u) {
    Context* ctx = u.ctx();
    Expr ex = expand(p);
    std::vector<std::vector<Expr>> parts;
    auto put = [&](long k, const Expr& c) {
        if (k < 0) throw UnsupportedDomainError("Sigma: expected a polynomial in the variable");
        if ((long)parts.size() <= k) parts.resize(k + 1);
        parts[k].push_back(c);
    };
    auto term = [&](const Expr& t) {
        if (t == u) return put(1, ctx->one());
        if (t.kind() == Kind::Pow && as<PowNode>(t).base == u && is_integer_number(as<PowNode>(t).exp))
            return put(num_of(as<PowNode>(t).exp).get_si(), ctx->one());
        if (t.kind() == Kind::Mul) {
            auto& m = as<MulNode>(t);
            for (size_t i = 0; i < m.factors.size(); ++i) {
                const Expr& f = m.factors[i];
                long k = f == u ? 1
                         : (f.kind() == Kind::Pow && as<PowNode>(f).base == u && is_integer_number(as<PowNode>(f).exp))
                             ? num_of(as<PowNode>(f).exp).get_si() : 0;
                if (k != 0) return put(k, div(t, pow_si(u, k)));
            }
        }
        if (depends_on(t, u)) throw UnsupportedDomainError("Sigma: expected a polynomial in the variable");
        put(0, t);
    };
    if (ex.kind() == Kind::Add) {
        auto& a = as<AddNode>(ex);
        if (!a.constant.is_zero()) put(0, number(ctx, a.constant));
        for (size_t i = 0; i < a.terms.size(); ++i) term(scale(a.coeffs[i], a.terms[i]));
    } else if (!is_zero(ex)) {
        term(ex);
    }
    std::vector<Expr> out;
    for (auto& v : parts) out.push_back(add(ctx, v));
    return out;
}

}  // namespace

bool EtaAlgebra::MonoLess::operator()(const Mono& a, const Mono& b) const {
    size_t n = std::min(a.size(), b.size());
    for (size_t i = 0; i < n; ++i) {
        int c = compare(a[i].first, b[i].first);
        if (c) return c < 0;
        if (a[i].second != b[i].second) return a[i].second < b[i].second;
    }
    return a.size() < b.size();
}

EtaAlgebra::EtaAlgebra(Expr var) : ctx_(var.ctx()), u_(std::move(var)) {
    if (u_.kind() != Kind::Symbol) throw UnsupportedDomainError("EtaAlgebra: the variable must be a symbol");
}

Expr EtaAlgebra::coeff(const Expr& e) const { return together(e); }

namespace {
// Collects contributions per monomial and canonicalises each coefficient once.
struct Builder {
    std::map<EtaAlgebra::Mono, std::vector<Expr>, EtaAlgebra::MonoLess> parts;
    void put(const EtaAlgebra::Mono& m, const Expr& c) {
        if (!is_zero(c)) parts[m].push_back(c);
    }
    void put_all(const EtaAlgebra::Element& f, const Expr& scale_by) {
        for (auto& [m, c] : f) put(m, mul(scale_by, c));
    }
    EtaAlgebra::Element finish(Context* ctx) {
        EtaAlgebra::Element out;
        for (auto& [m, cs] : parts) {
            check_deadline();
            Expr c = together(add(ctx, cs));
            if (!is_zero(c)) out.emplace(m, c);
        }
        return out;
    }
};
}  // namespace

void EtaAlgebra::accumulate(Element& out, const Mono& m, const Expr& c) const {
    auto it = out.find(m);
    if (it == out.end()) {
        Expr k = coeff(c);
        if (!is_zero(k)) out.emplace(m, k);
        return;
    }
    Expr k = coeff(wolfsymb::add(it->second, c));
    if (is_zero(k)) out.erase(it);
    else it->second = k;
}

EtaAlgebra::Element EtaAlgebra::scalar(const Expr& c) const {
    Element out;
    Expr k = coeff(c);
    if (!is_zero(k)) out.emplace(Mono{}, k);
    return out;
}

EtaAlgebra::Element EtaAlgebra::add(const Element& a, const Element& b) const {
    Element out = a;
    for (auto& [m, c] : b) accumulate(out, m, c);
    return out;
}

EtaAlgebra::Element EtaAlgebra::scale(const Expr& c, const Element& a) const {
    Builder b;
    b.put_all(a, c);
    return b.finish(ctx_);
}

std::pair<Expr, long> EtaAlgebra::base_point(const Expr& c) const {
    Expr k = together(c);
    if (!is_number(k)) throw UnsupportedDomainError("eta: shifts must be Gaussian rational numbers");
    const Num& v = num_of(k);
    fmpz_t fl;
    fmpz_init(fl);
    fmpz_fdiv_q(fl, fmpq_numref(v.im()), fmpq_denref(v.im()));
    if (!fmpz_fits_si(fl) || fmpz_cmp_si(fl, 1L << 20) > 0 || fmpz_cmp_si(fl, -(1L << 20)) < 0) {
        fmpz_clear(fl);
        throw UnsupportedDomainError("eta: shift too large");
    }
    long m = fmpz_get_si(fl);
    fmpz_clear(fl);
    Num base = v - Num::imaginary_unit() * Num(m);
    return {number(ctx_, base), m};
}

EtaAlgebra::Element EtaAlgebra::shift_word(const Expr& base, const EtaWord& w, long m) const {
    // η_w(u + base + i m) in words at u + base (twists Z_W = prod z_j, z_k = twist of the last letter):
    //   up:   η_W(x + i) = Z_W η_W(x) - z_k x^-|s_k| η_{W'}(x + i)
    //   down: η_W(x - i) = Z_W η_W(x) + Z_{W'} (x - i)^-|s_k| η_{W'}(x)
    if (w.empty()) return scalar(ctx_->one());
    std::string bkey = num_of(base).to_string();
    {
        std::lock_guard<std::mutex> lock(mu_);
        auto it = shift_cache_.find({bkey, w, m});
        if (it != shift_cache_.end()) return it->second;
    }
    Element out;
    EtaWord pre(w.begin(), w.end() - 1);
    const int sk = eta_index(w.back());
    const Expr ZW = integer(ctx_, eta_twist(w)), ZWp = integer(ctx_, eta_twist(pre)), zk = integer(ctx_, w.back() < 0 ? -1 : 1);
    if (m == 0) {
        out.emplace(Mono{{base, w}}, ctx_->one());
    } else if (m > 0) {
        Expr x = wolfsymb::add(u_, wolfsymb::add(base, number(ctx_, Num::imaginary_unit() * Num(m - 1))));
        Builder b;
        b.put_all(shift_word(base, w, m - 1), ZW);
        b.put_all(shift_word(base, pre, m), neg(wolfsymb::mul(zk, pow_si(x, -sk))));
        out = b.finish(ctx_);
    } else {
        Expr xm = wolfsymb::add(u_, wolfsymb::add(base, number(ctx_, Num::imaginary_unit() * Num(m))));
        Builder b;
        b.put_all(shift_word(base, w, m + 1), ZW);
        b.put_all(shift_word(base, pre, m + 1), wolfsymb::mul(ZWp, pow_si(xm, -sk)));
        out = b.finish(ctx_);
    }
    std::lock_guard<std::mutex> lock(mu_);
    shift_cache_.emplace(std::make_tuple(bkey, w, m), out);
    return out;
}

EtaAlgebra::Element EtaAlgebra::eta(const EtaWord& w, const Expr& shift) const {
    if (w.empty()) return scalar(ctx_->one());
    auto [base, m] = base_point(shift);
    return shift_word(base, w, m);
}

EtaAlgebra::Element EtaAlgebra::mul(const Element& a, const Element& b) const {
    Builder out;
    for (auto& [ma, ca] : a)
        for (auto& [mb, cb] : b) {
            check_deadline();
            // Merge the two sorted factor lists class by class.
            std::vector<std::pair<Mono, long>> partial{{Mono{}, 1}};
            size_t i = 0, j = 0;
            while (i < ma.size() || j < mb.size()) {
                int c = i == ma.size() ? 1 : j == mb.size() ? -1 : compare(ma[i].first, mb[j].first);
                if (c != 0) {
                    const Factor& f = c < 0 ? ma[i++] : mb[j++];
                    for (auto& p : partial) p.first.push_back(f);
                    continue;
                }
                auto prod = stuffle(ma[i].second, mb[j].second);
                std::vector<std::pair<Mono, long>> next;
                for (auto& p : partial)
                    for (auto& [w, n] : prod) {
                        Mono m = p.first;
                        m.push_back({ma[i].first, w});
                        next.push_back({std::move(m), p.second * n});
                    }
                partial = std::move(next);
                ++i, ++j;
            }
            Expr c = wolfsymb::mul(ca, cb);
            for (auto& [m, n] : partial) out.put(m, wolfsymb::mul(integer(ctx_, n), c));
        }
    return out.finish(ctx_);
}

EtaAlgebra::Element EtaAlgebra::shift(const Element& f, const Expr& delta) const {
    Expr d = together(delta);
    if (!is_number(d)) throw UnsupportedDomainError("eta: shifts must be Gaussian rational numbers");
    ExprMap<Expr> sub{{u_, wolfsymb::add(u_, d)}};
    Builder out;
    for (auto& [m, c] : f) {
        Element t = scalar(substitute(c, sub));
        for (auto& [base, w] : m) t = mul(t, eta(w, wolfsymb::add(base, d)));
        out.put_all(t, ctx_->one());
    }
    return out.finish(ctx_);
}

EtaAlgebra::Element EtaAlgebra::diff(const Element& f) const {
    Builder out;
    for (auto& [m, c] : f) {
        out.put(m, wolfsymb::diff(c, u_));
        for (size_t i = 0; i < m.size(); ++i)
            for (size_t j = 0; j < m[i].second.size(); ++j) {
                Mono n = m;
                int x = m[i].second[j];
                n[i].second[j] = x < 0 ? x - 1 : x + 1;  // the index grows, the twist stays
                out.put(n, wolfsymb::mul(integer(ctx_, -eta_index(x)), c));
            }
    }
    return out.finish(ctx_);
}

EtaAlgebra::Element EtaAlgebra::from_expr(const Expr& e) const {
    ExprMap<bool> memo;
    ExprMap<Element> done;
    std::function<Element(const Expr&)> conv = [&](const Expr& x) -> Element {
        if (!contains_eta(x, memo)) return scalar(x);
        auto it = done.find(x);
        if (it != done.end()) return it->second;
        Element r;
        switch (x.kind()) {
            case Kind::Add: {
                auto& a = as<AddNode>(x);
                Builder b;
                if (!a.constant.is_zero()) b.put(Mono{}, number(ctx_, a.constant));
                for (size_t i = 0; i < a.terms.size(); ++i) b.put_all(conv(a.terms[i]), number(ctx_, a.coeffs[i]));
                r = b.finish(ctx_);
                break;
            }
            case Kind::Mul: {
                auto& m = as<MulNode>(x);
                std::vector<Expr> plain{number(ctx_, m.coeff)};
                std::vector<Expr> with;
                for (auto& f : m.factors) (contains_eta(f, memo) ? with : plain).push_back(f);
                r = scalar(wolfsymb::mul(ctx_, plain));
                for (auto& f : with) r = mul(r, conv(f));
                break;
            }
            case Kind::Pow: {
                auto& p = as<PowNode>(x);
                if (!is_integer_number(p.exp) || num_of(p.exp).is_negative_real() || !num_of(p.exp).fits_si())
                    throw UnsupportedDomainError("eta: only nonnegative integer powers of eta functions are supported");
                long k = num_of(p.exp).get_si();
                Element base = conv(p.base), acc = scalar(ctx_->one());
                while (k > 0) {
                    if (k & 1) acc = mul(acc, base);
                    k >>= 1;
                    if (k) base = mul(base, base);
                }
                r = acc;
                break;
            }
            case Kind::Call: {
                auto& c = as<CallNode>(x);
                if (c.head->name != "eta" || c.head->is_derivative())
                    throw UnsupportedDomainError("eta: functions of eta functions are not supported");
                if (contains_eta(c.args[0], memo)) throw UnsupportedDomainError("eta: nested eta functions");
                Expr shift = together(sub(c.args[0], u_));
                if (!is_number(shift))
                    throw UnsupportedDomainError("eta: the argument must be the variable plus a Gaussian rational shift");
                r = eta(eta_indices(x, 1), shift);
                break;
            }
            default:
                throw UnsupportedDomainError("eta: unsupported expression");
        }
        done.emplace(x, r);
        return r;
    };
    return conv(e);
}

Expr EtaAlgebra::to_expr(const Element& f) const {
    std::vector<Expr> terms;
    for (auto& [m, c] : f) {
        std::vector<Expr> fs{c};
        for (auto& [base, w] : m) fs.push_back(eta_call(wolfsymb::add(u_, base), w));
        terms.push_back(wolfsymb::mul(ctx_, fs));
    }
    return wolfsymb::add(ctx_, terms);
}

// ---------------------------------------------------------------- Σ

EtaAlgebra::Poles EtaAlgebra::partial_fractions(const Expr& r) const {
    Poles out;
    Expr t = together(r);
    auto [num, den] = fraction(t);
    if (!depends_on(den, u_)) {
        out.poly = t;
        return out;
    }
    Expr fac = factor(den, true);
    std::vector<Expr> factors = fac.kind() == Kind::Mul ? as<MulNode>(fac).factors : std::vector<Expr>{fac};
    std::vector<Expr> pole_parts;
    for (const Expr& f : factors) {
        auto [b, k] = split_power(f);
        if (!depends_on(b, u_)) continue;
        if (degree(b, u_) != 1) throw UnsupportedDomainError("Sigma: the poles must be at Gaussian rational points");
        Expr alpha = wolfsymb::coeff(b, u_), beta = substitute(expand(b), ExprMap<Expr>{{u_, ctx_->zero()}});
        Expr a = together(neg(div(beta, alpha)));
        if (!is_number(a)) throw UnsupportedDomainError("Sigma: the poles must be at Gaussian rational points");
        long mult = num_of(k).get_si();
        SeriesResult s = series(t, u_, a, false, Num(-1));
        std::vector<Expr> cs;
        for (long j = 1; j <= mult; ++j) {
            Expr c = s.coefficient(Num(-j));
            cs.push_back(c);
            pole_parts.push_back(wolfsymb::mul(c, pow_si(sub(u_, a), -j)));
        }
        out.at.push_back({a, cs});
    }
    out.poly = together(sub(t, wolfsymb::add(ctx_, pole_parts)));
    if (depends_on(fraction(out.poly).second, u_)) throw Error("InternalError", "E_INTERNAL", "Sigma: partial fractions failed");
    return out;
}

Expr EtaAlgebra::bernoulli_sigma(const Expr& p) const {
    // Σ[u^k] = -i^k B_{k+1}(-iu)/(k+1),  B_n(x) = sum_j C(n, j) B_j x^(n-j).
    std::vector<Expr> cs = poly_coeffs(p, u_);
    std::vector<Expr> parts;
    for (size_t k = 0; k < cs.size(); ++k) {
        if (is_zero(cs[k])) continue;
        long n = (long)k + 1;
        for (long j = 0; j <= n; ++j) {
            Num b = bernoulli(j);
            if (b.is_zero()) continue;
            // -i^k/(k+1) C(n, j) B_j (-i)^(n-j) u^(n-j)
            Num c = -(i_pow((long)k) / Num(n) * binomial(n, j) * b * i_pow(-(n - j)));
            parts.push_back(wolfsymb::mul(ctx_, {number(ctx_, c), cs[k], pow_si(u_, n - j)}));
        }
    }
    return wolfsymb::add(ctx_, parts);
}

Expr EtaAlgebra::euler_sigma(const Expr& p) const {
    // The polynomial P with P(u) + P(u + i) = p: for u^k, P = i^k E_k(-iu)/2 with the
    // Euler polynomials E_n(x) = sum_j C(n, j) E_j(0) x^(n-j), E_j(0) = -2 (2^(j+1) - 1) B_(j+1)/(j+1).
    std::vector<Expr> cs = poly_coeffs(p, u_);
    std::vector<Expr> parts;
    for (size_t k = 0; k < cs.size(); ++k) {
        if (is_zero(cs[k])) continue;
        long n = (long)k;
        for (long j = 0; j <= n; ++j) {
            Num e = -(Num(2) * (Num(2).pow_si(j + 1) - Num(1)) * bernoulli(j + 1) / Num(j + 1));
            if (e.is_zero()) continue;
            Num c = i_pow(n) / Num(2) * binomial(n, j) * e * i_pow(-(n - j));
            parts.push_back(wolfsymb::mul(ctx_, {number(ctx_, c), cs[k], pow_si(u_, n - j)}));
        }
    }
    return wolfsymb::add(ctx_, parts);
}

EtaAlgebra::Element EtaAlgebra::sigma_rational(const Expr& r) const {
    Poles P = partial_fractions(r);
    Builder out;
    out.put(Mono{}, bernoulli_sigma(P.poly));
    for (auto& [a, cs] : P.at)  // Σ[(u - a)^-j] = η_j(u - a)
        for (size_t j = 0; j < cs.size(); ++j) out.put_all(eta(EtaWord{(int)j + 1}, neg(a)), cs[j]);
    return out.finish(ctx_);
}

EtaAlgebra::Element EtaAlgebra::sigma0(const Expr& r, const EtaWord& W) const {
    check_deadline();
    if (W.empty()) return sigma_rational(r);
    EtaWord Wp(W.begin(), W.end() - 1);
    const int sk = eta_index(W.back()), ZW = eta_twist(W), ZWp = eta_twist(Wp);
    // u^-j η_W(u) = Z_W u^-j η_W(u + i) + Z_W' u^-(j+s_k) η_W'(u + i) and
    // Σ[u^-t η_X(u + i)] = Z_X η_{X,(t, Z_X)}, so Σ[u^-j η_W] = η_{W,(j,Z_W)} + η_{W',(j+s_k,Z_W')}.
    auto pole_at_zero = [&](long j) {
        EtaWord a = W, b = Wp;
        a.push_back(ZW < 0 ? -(int)j : (int)j);
        b.push_back(ZWp < 0 ? -((int)j + sk) : (int)j + sk);
        return add(eta(a, ctx_->zero()), eta(b, ctx_->zero()));
    };
    auto sigma_element = [&](const Element& f, Builder& into, const Expr& sign) {
        for (auto& [m, c] : f) {
            if (m.empty()) into.put_all(sigma_rational(c), sign);
            else into.put_all(sigma0(c, m[0].second), sign);  // class 0, shorter words
        }
    };
    Poles P = partial_fractions(r);
    Builder out;
    for (auto& [a, cs] : P.at) {
        const Num& av = num_of(a);
        if (!fmpq_is_zero(av.re()) || !fmpz_is_one(fmpq_denref(av.im())))
            throw UnsupportedDomainError("Sigma: a pole off the lattice of the eta word's argument");
        long m = -fmpz_get_si(fmpq_numref(av.im()));  // pole at u = -i m
        for (size_t jj = 0; jj < cs.size(); ++jj) {
            long j = (long)jj + 1;
            if (is_zero(cs[jj])) continue;
            if (m == 0) {
                out.put_all(pole_at_zero(j), cs[jj]);
                continue;
            }
            // Σ[(u + i m)^-j η_W(u)] = G(u + i m),  G = Σ_v[v^-j η_W(v - i m)].
            Builder g;
            Element X = shift_word(ctx_->zero(), W, -m);
            Element rest;
            for (auto& [mono, q] : X) {
                if (mono.size() == 1 && mono[0].second == W) {  // coefficient Z_W^m = +-1
                    if (!is_number(q)) throw Error("InternalError", "E_INTERNAL", "Sigma: unexpected shift coefficient");
                    g.put_all(pole_at_zero(j), q);
                } else {
                    rest.emplace(mono, wolfsymb::mul(q, pow_si(u_, -j)));
                }
            }
            sigma_element(rest, g, ctx_->one());
            out.put_all(shift(g.finish(ctx_), number(ctx_, Num::imaginary_unit() * Num(m))), cs[jj]);
        }
    }
    if (!is_zero(P.poly)) {
        // Σ[p η_W] = P η_W - Σ[z_k P(u + i) u^-s_k η_{W'}(u + i)] with P(u) - Z_W P(u + i) = p
        // (Bernoulli polynomials for Z_W = 1, Euler polynomials for Z_W = -1).
        Expr Pp = ZW > 0 ? bernoulli_sigma(P.poly) : euler_sigma(P.poly);
        out.put_all(eta(W, ctx_->zero()), Pp);
        Expr Pi = substitute(Pp, ExprMap<Expr>{{u_, wolfsymb::add(u_, imaginary_unit(ctx_))}});
        Element T = scale(wolfsymb::mul(integer(ctx_, ZW * ZWp), wolfsymb::mul(Pi, pow_si(u_, -sk))),
                          shift_word(ctx_->zero(), Wp, 1));
        sigma_element(T, out, ctx_->minus_one());
    }
    return out.finish(ctx_);
}

EtaAlgebra::Element EtaAlgebra::sigma(const Element& f) const {
    Builder out;
    Expr rational = ctx_->zero();
    for (auto& [m, c] : f) {
        if (m.empty()) { rational = c; continue; }
        if (m.size() > 1) throw UnsupportedDomainError("Sigma: products of eta functions at different shift classes");
        const Expr& base = m[0].first;
        if (is_zero(base)) {
            out.put_all(sigma0(c, m[0].second), ctx_->one());
        } else {  // Σ_u[r(u) η_w(u + b)] = G(u + b),  G = Σ_v[r(v - b) η_w(v)]
            Expr rv = substitute(c, ExprMap<Expr>{{u_, sub(u_, base)}});
            out.put_all(shift(sigma0(rv, m[0].second), base), ctx_->one());
        }
    }
    if (!is_zero(rational)) out.put_all(sigma_rational(rational), ctx_->one());
    Element r = out.finish(ctx_);
    // Zero-mode: the purely rational part has no constant term at u = oo.
    auto it = r.find(Mono{});
    if (it != r.end()) {
        Expr poly = partial_fractions(it->second).poly;
        Expr c0 = together(substitute(poly, ExprMap<Expr>{{u_, ctx_->zero()}}));
        if (!is_zero(c0)) r = add(r, scalar(neg(c0)));
    }
    return r;
}

}  // namespace wolfsymb
