#include "hyperlog/hyperlog.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <mutex>

#include "core/cite.hpp"
#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"
#include "polylog/rules.hpp"
#include "tools/tools.hpp"

namespace wolfsymb::hyperlog {

namespace {

struct NotReducible : Error {
    explicit NotReducible(const std::string& m) : Error("UnsupportedDomainError", "E_NOT_LINEARLY_REDUCIBLE", m) {}
};
struct Divergent : Error {
    explicit Divergent(const std::string& m) : Error("UnsupportedDomainError", "E_DIVERGENT", m) {}
};
struct Contour : Error {
    explicit Contour(const std::string& m) : Error("UnsupportedDomainError", "E_CONTOUR", m) {}
};

std::recursive_mutex& mu() {
    static auto& m = *new std::recursive_mutex;
    return m;
}

Context* C() { return Context::default_context(); }

using Word = std::vector<Expr>;

std::string pr(const Expr& e) { return print_text(e, "core"); }      // keys
std::string ps(const Expr& e) { return print_text(e, "surface"); }  // messages

Expr canon(const Expr& e) {
    if (is_number(e) || e.kind() == Kind::Symbol) return e;
    return cancel(together(e));
}

bool zero(const Expr& e) { return is_zero(e) || is_zero(canon(e)); }

bool has_denominator(const Expr& e) {
    for (const Expr& n : postorder(e))
        if (n.kind() == Kind::Pow) {
            auto& p = as<PowNode>(n);
            if (!is_number(p.base) && (!is_number(p.exp) || num_of(p.exp).compare(Num(0)) < 0)) return true;
        }
    return false;
}

Expr simp(const Expr& c) {
    if (is_zero(c) || is_number(c)) return c;
    if (has_denominator(c)) return cancel(together(c));
    Expr r = expand(c);
    return zeta_reduce(r);
}

std::string wkey(const Word& w) {
    std::string s;
    for (auto& l : w) s += pr(l) + "|";
    return s;
}

bool depends_any(const Expr& e, const std::vector<Expr>& V) {
    for (auto& v : V)
        if (depends_on(e, v)) return true;
    return false;
}

// ---------------------------------------------------------------- linear combinations of words and of fibrations

struct WLinE {
    Word w;
    Expr c;
};
using WLin = std::map<std::string, WLinE>;

void wadd(WLin& L, const Word& w, const Expr& c) {
    if (is_zero(c)) return;
    auto k = wkey(w);
    auto it = L.find(k);
    if (it == L.end()) L.emplace(k, WLinE{w, c});
    else it->second.c = add(it->second.c, c);
}

void wclean(WLin& L) {
    for (auto it = L.begin(); it != L.end();) {
        it->second.c = simp(it->second.c);
        it = is_zero(it->second.c) ? L.erase(it) : std::next(it);
    }
}

void shuffle_into(const Word& a, const Word& b, const Expr& c, WLin& out) {
    Word cur;
    std::function<void(size_t, size_t)> rec = [&](size_t i, size_t j) {
        if (i == a.size() && j == b.size()) { wadd(out, cur, c); return; }
        if (i < a.size()) { cur.push_back(a[i]); rec(i + 1, j); cur.pop_back(); }
        if (j < b.size()) { cur.push_back(b[j]); rec(i, j + 1); cur.pop_back(); }
    };
    rec(0, 0);
}

WLin wmul(const WLin& A, const WLin& B) {
    WLin out;
    for (auto& [ka, a] : A)
        for (auto& [kb, b] : B) shuffle_into(a.w, b.w, mul(a.c, b.c), out);
    return out;
}

struct Term {
    std::vector<Word> ws;
    Expr c;
};
using Sum = std::map<std::string, Term>;

std::string tkey(const std::vector<Word>& ws) {
    std::string s;
    for (auto& w : ws) s += wkey(w) + "#";
    return s;
}

void sadd(Sum& S, const std::vector<Word>& ws, const Expr& c) {
    if (is_zero(c)) return;
    auto k = tkey(ws);
    auto it = S.find(k);
    if (it == S.end()) S.emplace(k, Term{ws, c});
    else it->second.c = add(it->second.c, c);
}

void sclean(Sum& S) {
    for (auto it = S.begin(); it != S.end();) {
        it->second.c = simp(it->second.c);
        it = is_zero(it->second.c) ? S.erase(it) : std::next(it);
    }
}

Sum sconst(size_t n, const Expr& c) {
    Sum S;
    sadd(S, std::vector<Word>(n), c);
    return S;
}

Sum smul(const Sum& A, const Sum& B) {
    Sum out;
    for (auto& [ka, a] : A)
        for (auto& [kb, b] : B) {
            // per slot shuffles
            std::vector<std::pair<std::vector<Word>, Expr>> acc{{{}, mul(a.c, b.c)}};
            for (size_t k = 0; k < a.ws.size(); ++k) {
                WLin sh;
                shuffle_into(a.ws[k], b.ws[k], C()->one(), sh);
                std::vector<std::pair<std::vector<Word>, Expr>> next;
                for (auto& [ws, c] : acc)
                    for (auto& [kk, e] : sh) {
                        auto w2 = ws;
                        w2.push_back(e.w);
                        next.push_back({w2, mul(c, e.c)});
                    }
                acc = std::move(next);
            }
            for (auto& [ws, c] : acc) sadd(out, ws, c);
        }
    return out;
}

Sum sscale(const Sum& A, const Expr& c) {
    Sum out;
    for (auto& [k, t] : A) sadd(out, t.ws, mul(c, t.c));
    return out;
}

void sacc(Sum& A, const Sum& B) {
    for (auto& [k, t] : B) sadd(A, t.ws, t.c);
}

Sum prepend_slot(const Sum& A, const Word& first) {
    Sum out;
    for (auto& [k, t] : A) {
        std::vector<Word> ws{first};
        ws.insert(ws.end(), t.ws.begin(), t.ws.end());
        sadd(out, ws, t.c);
    }
    return out;
}

// ---------------------------------------------------------------- numerical checks of the region

Expr sample_point(const Expr& e, int which) {
    ExprMap<Expr> m;
    int i = 0;
    for (auto& s : free_symbols(e)) {
        long p = 3 + 7 * i + 11 * which, q = 5 + 3 * i + 2 * which;
        m[s] = number(C(), Num(p, (unsigned long)q));
        ++i;
    }
    return m.empty() ? e : substitute(e, m);
}

// Whether a letter lies on the path (0, oo) at some of a few positive points (numbers: exactly that number).
bool on_path(const Expr& letter) {
    for (int k = 0; k < (is_number(letter) ? 1 : 6); ++k) {
        try {
            auto v = evaluate_arb_doubles(sample_point(letter, k), 15);
            if (std::fabs(v.imag_d) < 1e-12 && v.real_d > 1e-12) return true;
        } catch (const Error&) {
        }
    }
    return false;
}

// The functions of the input must be analytic for positive variables (their branch is ambiguous otherwise); letters on
// the path that arise during the integration are passed by the contour (period below).
void check_letter(const Expr& l, const char* where) {
    if (on_path(l))
        throw Contour(std::string(where) + ": the letter " + ps(l) +
                      " lies on the path (0, oo): the input has a branch point at positive values of the variables");
}

// ---------------------------------------------------------------- series of L_w(z) at z = 0

using Ser = std::map<std::pair<int, int>, Expr>;  // (power of z, power of log z) -> coefficient

Ser series0(const Word& w, int order) {
    Context* ctx = C();
    Ser cur{{{0, 0}, ctx->one()}};
    for (size_t i = w.size(); i-- > 0;) {
        Ser out;
        auto put = [&](int k, int j, const Expr& c) {
            if (is_zero(c)) return;
            auto it = out.find({k, j});
            if (it == out.end()) out.emplace(std::make_pair(k, j), c);
            else it->second = add(it->second, c);
        };
        // int_0^z t^(m-1) log^j t dt = sum_r (-1)^r j!/(j-r)! z^m log^(j-r) z / m^(r+1)
        auto ipow = [&](int m, int j, const Expr& c) {
            Num fact(1), mp(m);
            for (int r = 0; r <= j; ++r) {
                Num f = fact / mp;
                if (r % 2) f = -f;
                put(m, j - r, mul(number(ctx, f), c));
                fact = fact * Num(j - r);
                mp = mp * Num(m);
            }
        };
        const Expr& a = w[i];
        bool a0 = zero(a);
        for (auto& [kj, c] : cur) {
            auto [k, j] = kj;
            if (a0) {
                if (k == 0) put(0, j + 1, mul(number(ctx, Num(1) / Num(j + 1)), c));
                else ipow(k, j, c);
            } else {
                // 1/(t - a) = -sum_n t^n / a^(n+1)
                for (int n = 0; k + n + 1 <= order; ++n) ipow(k + n + 1, j, neg(mul(c, pow_si(a, -(long)n - 1))));
            }
        }
        for (auto it = out.begin(); it != out.end();) {
            it->second = simp(it->second);
            it = (is_zero(it->second) || it->first.first > order) ? out.erase(it) : std::next(it);
        }
        cur = std::move(out);
    }
    return cur;
}

// ---------------------------------------------------------------- partial fractions in z

struct RT {
    bool pole = false;  // poly: c z^k (k >= 0); pole: c (z - tau)^-k (k >= 1)
    int k = 0;
    Expr tau, c;
};

std::pair<Expr, Expr> linear_parts(const Expr& base, const Expr& z) {  // base = b z + c0
    Expr c0 = expand(replace(base, z, C()->zero()));
    Expr b = expand(div(expand(sub(base, c0)), z));
    return {b, c0};
}

std::vector<RT> pieces(const Expr& R, const Expr& z) {
    Context* ctx = C();
    if (!depends_on(R, z)) return {RT{false, 0, Expr(), R}};
    Expr a = apart(R, z);
    std::vector<RT> out;
    std::vector<Expr> poly;
    std::vector<std::pair<Num, Expr>> terms;
    if (a.kind() == Kind::Add) {
        auto& s = as<AddNode>(a);
        if (!s.constant.is_zero()) poly.push_back(number(ctx, s.constant));
        for (size_t i = 0; i < s.terms.size(); ++i) terms.push_back({s.coeffs[i], s.terms[i]});
    } else {
        terms.push_back({Num(1), a});
    }
    for (auto& [k, t] : terms) {
        std::vector<Expr> fs = t.kind() == Kind::Mul ? as<MulNode>(t).factors : std::vector<Expr>{t};
        Num coeff = t.kind() == Kind::Mul ? k * as<MulNode>(t).coeff : k;
        std::vector<Expr> cs{number(ctx, coeff)};
        Expr pole_base;
        long pole_order = 0;
        bool polynomial = true;
        for (auto& f : fs) {
            if (!depends_on(f, z)) { cs.push_back(f); continue; }
            if (f.kind() == Kind::Pow && is_integer_number(as<PowNode>(f).exp) && num_of(as<PowNode>(f).exp).compare(Num(0)) < 0 &&
                !(as<PowNode>(f).base == z)) {
                if (pole_base) throw NotReducible("hyperlog: partial fractions left a product of poles in " + ps(z));
                pole_base = as<PowNode>(f).base;
                pole_order = -num_of(as<PowNode>(f).exp).get_si();
                polynomial = false;
                continue;
            }
            if (f.kind() == Kind::Pow && as<PowNode>(f).base == z && is_integer_number(as<PowNode>(f).exp) &&
                num_of(as<PowNode>(f).exp).compare(Num(0)) < 0) {
                pole_base = z;
                pole_order = -num_of(as<PowNode>(f).exp).get_si();
                polynomial = false;
                continue;
            }
            cs.push_back(f);  // a polynomial factor in z
        }
        Expr c = mul(ctx, cs);
        if (polynomial) { poly.push_back(c); continue; }
        if (depends_on(c, z)) throw NotReducible("hyperlog: unexpected partial fraction " + ps(t));
        if (degree(pole_base, z) != 1)
            throw NotReducible("hyperlog: the denominator factor " + ps(pole_base) + " is not linear in " + ps(z));
        auto [b, c0] = linear_parts(pole_base, z);
        Expr tau = canon(neg(div(c0, b)));
        out.push_back(RT{true, (int)pole_order, tau, simp(mul(c, pow_si(b, -pole_order)))});
    }
    Expr P = expand(add(ctx, poly));
    if (!is_zero(P))
        for (auto& [ex, c] : coefficients(P, {z})) out.push_back(RT{false, (int)ex[0], Expr(), c});
    return out;
}

Expr rt_expr(const RT& r, const Expr& z) {
    if (r.pole) return mul(r.c, pow_si(sub(z, r.tau), -r.k));
    return mul(r.c, pow_si(z, r.k));
}

// Partial fractions with merged coefficients: pieces keyed by (pole, order)
using Pieces = std::map<std::string, RT>;

void padd(Pieces& P, const RT& r) {
    if (is_zero(r.c)) return;
    std::string key = (r.pole ? "p" + std::to_string(r.k) + ":" + pr(r.tau) : "z" + std::to_string(r.k));
    auto it = P.find(key);
    if (it == P.end()) P.emplace(key, r);
    else it->second.c = add(it->second.c, r.c);
}

// r(z)/(z - s) in partial fractions, times f
void over_linear(const RT& r, const Expr& s, const Expr& f, Pieces& P) {
    Expr c = mul(f, r.c);
    if (!r.pole) {  // z^k/(z - s) = sum_(j<k) s^(k-1-j) z^j + s^k/(z - s)
        for (int j = 0; j < r.k; ++j)
            if (j == r.k - 1 || !zero(s)) padd(P, RT{false, j, Expr(), mul(c, pow_si(s, r.k - 1 - j))});
        if (r.k == 0) padd(P, RT{true, 1, s, c});
        else if (!zero(s)) padd(P, RT{true, 1, s, mul(c, pow_si(s, r.k))});
        return;
    }
    Expr d = canon(sub(s, r.tau));
    if (is_zero(d)) { padd(P, RT{true, r.k + 1, r.tau, c}); return; }
    // (z - t)^-k/(z - s) = d^-k/(z - s) - sum_(j=1..k) d^-(k-j+1) (z - t)^-j,  d = s - t
    padd(P, RT{true, 1, s, mul(c, pow_si(d, -r.k))});
    for (int j = 1; j <= r.k; ++j) padd(P, RT{true, j, r.tau, neg(mul(c, pow_si(d, -(long)(r.k - j + 1))))});
}

// A primitive of sum R_w(z) L_w(z): pieces (R', w') with sum R' L_w' differentiating to it. Longest words first, so
// that the remainders of the integrations by parts are merged word by word.
void prim(const std::vector<std::pair<Expr, Word>>& terms, const Expr& z, std::vector<std::pair<RT, Word>>& out) {
    Context* ctx = C();
    struct Entry {
        Word w;
        Pieces p;
    };
    std::map<size_t, std::map<std::string, Entry>> by_length;
    for (auto& [R, w] : terms) {
        auto& e = by_length[w.size()][wkey(w)];
        e.w = w;
        for (auto& r : pieces(R, z)) padd(e.p, r);
    }
    while (!by_length.empty()) {
        auto last = std::prev(by_length.end());
        auto layer = std::move(last->second);
        size_t len = last->first;
        by_length.erase(last);
        for (auto& [wk, e] : layer) {
            check_deadline();
            for (auto& [k, p] : e.p) {
                p.c = simp(p.c);
                if (is_zero(p.c)) continue;
                if (p.pole && p.k == 1) {
                    Word w2{p.tau};
                    w2.insert(w2.end(), e.w.begin(), e.w.end());
                    out.push_back({RT{false, 0, Expr(), p.c}, w2});
                    continue;
                }
                RT up = p.pole ? RT{true, p.k - 1, p.tau, div(p.c, integer(ctx, 1 - p.k))}
                               : RT{false, p.k + 1, Expr(), div(p.c, integer(ctx, p.k + 1))};
                out.push_back({up, e.w});
                if (len) {
                    Word rest(e.w.begin() + 1, e.w.end());
                    auto& t = by_length[len - 1][wkey(rest)];
                    t.w = rest;
                    over_linear(up, e.w[0], integer(ctx, -1), t.p);
                }
            }
        }
    }
}

// ---------------------------------------------------------------- regularised limits of constants

struct LetterAt0 {
    bool zero = false;
    long d = 0;
    Expr lead;
};

LetterAt0 at0(const Expr& s, const Expr& z) {
    LetterAt0 r;
    if (zero(s)) { r.zero = true; return r; }
    if (!depends_on(s, z)) { r.lead = s; return r; }
    auto [num, den] = fraction(together(s));
    auto low = [&](const Expr& p, long& e, Expr& c) {
        auto cs = coefficients(p, {z});
        e = -1;
        for (auto& [ex, cc] : cs)
            if (e < 0 || ex[0] < e) { e = ex[0]; c = cc; }
    };
    long e1, e2;
    Expr c1, c2;
    low(num, e1, c1);
    low(den, e2, c2);
    r.d = e1 - e2;
    r.lead = canon(div(c1, c2));
    return r;
}

std::map<std::string, WLin>& reglim_memo() {
    static auto& m = *new std::map<std::string, WLin>;
    return m;
}

// Reg_{z -> 0} C_u (letters rational in z) as a combination of constant words (letters free of z)
WLin reglim(const Word& u, const Expr& z) {
    Context* ctx = C();
    WLin out;
    if (u.empty()) { wadd(out, {}, ctx->one()); return out; }
    std::string key = wkey(u) + "@" + pr(z);
    auto it = reglim_memo().find(key);
    if (it != reglim_memo().end()) return it->second;
    std::vector<LetterAt0> L;
    long N = 0;
    bool any = false;
    for (auto& s : u) {
        L.push_back(at0(s, z));
        if (!L.back().zero) { N = any ? std::min(N, L.back().d) : L.back().d; any = true; }
    }
    if (!any) return reglim_memo().emplace(key, out).first->second;  // C_{0^n} = 0
    auto lim = [&](size_t i) { return (!L[i].zero && L[i].d == N) ? L[i].lead : ctx->zero(); };
    size_t n = u.size(), p = n;
    for (size_t i = n; i-- > 0;)
        if (!L[i].zero && L[i].d == N) { p = i; break; }
    // limit of a letter of u by value (the letters of a shuffle keep their identity through their expressions)
    std::map<std::string, Expr> limit_of;
    for (size_t i = 0; i < n; ++i) limit_of[pr(u[i])] = lim(i);
    auto limw = [&](const Word& x) {
        Word r;
        for (auto& l : x) r.push_back(limit_of.at(pr(l)));
        return r;
    };
    if (p == n - 1) {
        wadd(out, limw(u), ctx->one());
    } else {
        Word P(u.begin(), u.begin() + (long)p), a(u.begin() + (long)p + 1, u.end());
        const Expr& sigma = u[p];
        for (size_t i = 0; i <= a.size(); ++i) {
            Word S;
            for (size_t r = i; r-- > 0;) S.push_back(a[r]);
            WLin sh;
            shuffle_into(P, S, integer(ctx, i % 2 ? -1 : 1), sh);
            WLin head;
            for (auto& [k, e] : sh) {
                Word X = e.w;
                X.push_back(sigma);
                wadd(head, limw(X), e.c);
            }
            Word T(a.begin() + (long)i, a.end());
            WLin tail = reglim(T, z);
            for (auto& [k, e] : wmul(head, tail)) wadd(out, e.w, e.c);
        }
    }
    wclean(out);
    return reglim_memo().emplace(key, out).first->second;
}

// A factor P of a letter difference that is not linear in z enters as the formal letter of the form d log P (monic in z).
// Distinct irreducible P give independent forms, so letters that are spurious (Panzer §3.5, Brown's compatible pairs)
// cancel exactly in the total; check_linear rejects those that remain.
constexpr const char* kNonlinear = "dlogLetter";

Expr nonlinear_letter(const Expr& P, const Expr& z) {
    Context* ctx = C();
    long d = degree(P, z);
    Expr lc = ctx->one();
    for (auto& [ex, c] : coefficients(expand(P), {z}))
        if (ex[0] == d) lc = c;
    return call(ctx->function(kNonlinear, 1), {canon(div(P, lc))}, ctx);
}

void check_linear(const Sum& S, const std::vector<Expr>& V) {
    for (auto& [k, t] : S)
        for (size_t i = 0; i < t.ws.size(); ++i)
            for (auto& l : t.ws[i])
                if (l.kind() == Kind::Call && as<CallNode>(l).head->name == kNonlinear)
                    throw NotReducible("hyperlog: the polynomial " + ps(fraction(as<CallNode>(l).args[0]).first) +
                                       " is not linear in " + ps(V[i]) + " (not linearly reducible in this order)");
}

// d log r in z as sum e/(z - tau) over the linear factors of r
std::vector<std::pair<Expr, long>> dlog_roots(const Expr& r, const Expr& z) {
    std::vector<std::pair<Expr, long>> out;
    if (!depends_on(r, z)) return out;
    auto [num, den] = fraction(together(r));
    for (int side = 0; side < 2; ++side) {
        Expr p = side ? den : num;
        if (!depends_on(p, z)) continue;
        Expr f = factor(p);
        std::vector<Expr> fs = f.kind() == Kind::Mul ? as<MulNode>(f).factors : std::vector<Expr>{f};
        for (auto& g : fs) {
            Expr base = g;
            long m = 1;
            if (g.kind() == Kind::Pow && is_integer_number(as<PowNode>(g).exp)) {
                base = as<PowNode>(g).base;
                m = num_of(as<PowNode>(g).exp).get_si();
            }
            if (!depends_on(base, z)) continue;
            if (degree(base, z) != 1) {
                out.push_back({nonlinear_letter(base, z), side ? -m : m});
                continue;
            }
            auto [b, c0] = linear_parts(base, z);
            out.push_back({canon(neg(div(c0, b))), side ? -m : m});
        }
    }
    return out;
}

// G(c; 1), shuffle-regularised with G(0; 1) = G(1; 1) = 0
std::map<std::string, Expr>& g1_memo() {
    static auto& m = *new std::map<std::string, Expr>;
    return m;
}

// log of a positive constant; rational numbers as sums over primes (so that products of logs combine)
Expr log_const(const Expr& q) {
    Context* ctx = C();
    Expr lg;
    if (!is_number(q) || !num_of(q).is_real() || num_of(q).compare(Num(0)) <= 0)
        return call(ctx->builtin(Builtin::Log), {q}, ctx);
    auto [a, b] = fraction(q);
    std::vector<Expr> parts;
    for (int side = 0; side < 2; ++side) {
        Num v = num_of(side ? b : a);
        for (long p = 2; p < 1000 && !v.is_one(); ++p) {
            long e = 0;
            while ((v / Num(p)).is_integer()) { v = v / Num(p); ++e; }
            if (e) parts.push_back(mul(integer(ctx, side ? -e : e), call(ctx->builtin(Builtin::Log), {integer(ctx, p)}, ctx)));
        }
        if (!v.is_one()) parts.push_back(mul(integer(ctx, side ? -1 : 1), call(ctx->builtin(Builtin::Log), {number(ctx, v)}, ctx)));
    }
    return add(ctx, parts);
}

// log of a quotient of polynomials with positive coefficients, over its factors; null if it is not manifestly one
Expr log_positive(const Expr& q) {
    Context* ctx = C();
    auto [a, b] = fraction(together(q));
    std::vector<Expr> parts;
    for (int side = 0; side < 2; ++side) {
        Expr f = factor(side ? b : a);
        std::vector<Expr> fs = f.kind() == Kind::Mul ? as<MulNode>(f).factors : std::vector<Expr>{f};
        if (f.kind() == Kind::Mul && !as<MulNode>(f).coeff.is_one()) fs.push_back(number(ctx, as<MulNode>(f).coeff));
        for (auto& g : fs) {
            Expr base = g;
            long m = side ? -1 : 1;
            if (g.kind() == Kind::Pow && is_integer_number(as<PowNode>(g).exp)) {
                base = as<PowNode>(g).base;
                m *= num_of(as<PowNode>(g).exp).get_si();
            }
            auto positive = [](const Num& c) { return c.is_real() && c.compare(Num(0)) > 0; };
            if (is_number(base)) {
                if (!positive(num_of(base))) return Expr();
                parts.push_back(mul(integer(ctx, m), log_const(base)));
                continue;
            }
            Expr e = expand(base);
            for (const Expr& n : postorder(e))
                if (n.kind() == Kind::Call) return Expr();
            if (e.kind() == Kind::Add) {
                auto& s = as<AddNode>(e);
                if (!s.constant.is_zero() && !positive(s.constant)) return Expr();
                for (auto& c : s.coeffs)
                    if (!positive(c)) return Expr();
            }
            parts.push_back(mul(integer(ctx, m), call(ctx->builtin(Builtin::Log), {base}, ctx)));
        }
    }
    return add(ctx, parts);
}

Expr reg_g1(const Word& w) {
    Context* ctx = C();
    if (w.empty()) return ctx->one();
    // G(a; 1) = log(1 - 1/a)
    if (w.size() == 1 && is_number(w[0]) && num_of(w[0]).is_real() && !is_zero(w[0]) && !is_one(w[0]))
        return log_const(sub(ctx->one(), pow_si(w[0], -1)));
    if (w.size() == 1 && !is_number(w[0])) {
        Expr l = log_positive(sub(ctx->one(), pow_si(w[0], -1)));
        if (l) return l;
    }
    auto key = wkey(w);
    auto it = g1_memo().find(key);
    if (it != g1_memo().end()) return it->second;
    size_t n = w.size();
    auto is1 = [&](const Expr& l) { return zero(sub(l, ctx->one())); };
    Expr r;
    if (zero(w.back())) {
        size_t k = 0;
        while (k < n && zero(w[n - 1 - k])) ++k;
        if (k == n) r = ctx->zero();
        else {
            Word wp(w.begin(), w.end() - 1);
            WLin sh;
            shuffle_into(Word{ctx->zero()}, wp, ctx->one(), sh);
            std::vector<Expr> parts;
            for (auto& [kk, e] : sh)
                if (wkey(e.w) != key) parts.push_back(neg(mul(e.c, reg_g1(e.w))));
            r = div(add(ctx, parts), integer(ctx, (long)k));
        }
    } else if (is1(w.front())) {
        size_t k = 0;
        while (k < n && is1(w[k])) ++k;
        if (k == n) r = ctx->zero();
        else {
            Word rest(w.begin() + 1, w.end());
            WLin sh;
            shuffle_into(Word{ctx->one()}, rest, ctx->one(), sh);
            std::vector<Expr> parts;
            for (auto& [kk, e] : sh)
                if (wkey(e.w) != key) parts.push_back(neg(mul(e.c, reg_g1(e.w))));
            r = div(add(ctx, parts), integer(ctx, (long)k));
        }
    } else {
        Word v = w;
        // letters in {0, 1, 2}: t -> 1 - t gives alternating sums, G(a1..an; 1) = (-1)^n G(1 - an, ..., 1 - a1; 1)
        bool dual = false, small = true;
        for (auto& l : w) {
            bool two = zero(sub(l, integer(ctx, 2)));
            dual = dual || two;
            small = small && (two || zero(l) || is1(l));
        }
        if (dual && small) {
            v.clear();
            for (size_t i = n; i-- > 0;) v.push_back(sub(ctx->one(), w[i]));
            r = reg_g1(v);
            if (n % 2) r = neg(r);
            return g1_memo().emplace(key, expand(r)).first->second;
        }
        std::vector<Expr> a{ctx->one()};
        a.insert(a.end(), w.begin(), w.end());
        r = call(ctx->function("mpl", -1), a, ctx);
    }
    r = expand(r);
    return g1_memo().emplace(key, r).first->second;
}

// C_u for letters free of every variable and off the path: x = y/(1 - y) maps w_s to w_{s/(1+s)} - w_1 (w_{-1} to -w_1)
Expr period_off_path(const Word& u) {
    Context* ctx = C();
    WLin acc;
    wadd(acc, {}, ctx->one());
    for (auto& s : u) {
        WLin next;
        Expr b;
        bool minus_one = zero(add(s, ctx->one()));
        if (!minus_one) b = canon(div(s, add(s, ctx->one())));
        for (auto& [k, e] : acc) {
            Word w = e.w;
            if (!minus_one) {
                Word w1 = w;
                w1.push_back(b);
                wadd(next, w1, e.c);
            }
            Word w2 = w;
            w2.push_back(ctx->one());
            wadd(next, w2, neg(e.c));
        }
        acc = std::move(next);
    }
    std::vector<Expr> parts;
    for (auto& [k, e] : acc) parts.push_back(mul(e.c, reg_g1(e.w)));
    return expand(add(ctx, parts));
}

std::map<std::string, Expr>& period_memo() {
    static auto& m = *new std::map<std::string, Expr>;
    return m;
}

// The smallest positive letter of u, if any (parameters: the order must be the same at all sample points)
bool smallest_positive(const Word& u, Expr& sigma) {
    int best = -1;
    for (int k = 0; k < 4; ++k) {
        int b = -1;
        double bv = 0;
        for (size_t i = 0; i < u.size(); ++i) {
            if (zero(u[i])) continue;
            auto v = evaluate_arb_doubles(sample_point(u[i], k), 15);
            if (std::fabs(v.imag_d) > 1e-12 || v.real_d <= 0) continue;
            if (b < 0 || v.real_d < bv * (1 - 1e-13)) { b = (int)i; bv = v.real_d; }
        }
        if (k && (b < 0) != (best < 0)) throw Contour("hyperlog: the sign of a letter depends on the parameters");
        if (k && b >= 0 && !zero(sub(u[(size_t)b], u[(size_t)best])))
            throw Contour("hyperlog: the order of the letters " + ps(u[(size_t)b]) + ", " + ps(u[(size_t)best]) +
                          " on the path depends on the parameters");
        if (!k) best = b;
    }
    if (best < 0) return false;
    sigma = u[(size_t)best];
    return true;
}

// C_u along a path from 0 to oo that passes above the positive letters (Panzer, Lemma 2.18; HyperInt breakUpContour).
// With sigma the smallest of them the path is 0 -> sigma, a half circle above sigma, sigma -> oo:
//   C_u = sum_{u = A s^k B} C_{A - sigma} (-i pi)^k/k! P_B,
//   P_B = sum_{B = s^i B' 0^j} (-log sigma)^i/i! G(B'/sigma; 1) (log sigma)^j/j!   (regularised at both ends).
Expr period(const Word& u) {
    Context* ctx = C();
    if (u.empty()) return ctx->one();
    Expr sigma;
    if (!smallest_positive(u, sigma)) return period_off_path(u);
    auto key = wkey(u);
    auto it = period_memo().find(key);
    if (it != period_memo().end()) return it->second;
    size_t n = u.size();
    std::vector<bool> at(n);
    for (size_t i = 0; i < n; ++i) at[i] = zero(sub(u[i], sigma));
    Expr ls = is_one(sigma) ? ctx->zero() : log_const(sigma);
    auto fact = [](size_t k) {
        Num f(1);
        for (size_t i = 2; i <= k; ++i) f *= Num((long)i);
        return f;
    };
    auto power = [&](const Expr& b, size_t k) {
        if (k == 0) return ctx->one();
        return mul(number(ctx, Num(1) / fact(k)), pow_si(b, (long)k));
    };
    std::vector<Expr> P(n + 1);  // P_B for the suffix B starting at b
    for (size_t b = 0; b <= n; ++b) {
        std::vector<Expr> parts;
        for (size_t i = b; i <= n; ++i) {
            if (i > b && !at[i - 1]) break;
            for (size_t j = n + 1; j-- > i;) {
                if (j < n && !zero(u[j])) break;
                Expr c = mul(power(neg(ls), i - b), power(ls, n - j));
                if (is_zero(c)) continue;
                Word w;
                for (size_t r = i; r < j; ++r) w.push_back(canon(div(u[r], sigma)));
                parts.push_back(mul(c, reg_g1(w)));
            }
        }
        P[b] = expand(add(ctx, parts));
    }
    Expr mip = neg(mul(imaginary_unit(ctx), constant(ctx, ConstantId::Pi)));
    std::vector<Expr> total;
    for (size_t a = 0; a <= n; ++a) {
        Word A;
        for (size_t r = 0; r < a; ++r) A.push_back(canon(sub(u[r], sigma)));
        Expr left = period(A);
        if (is_zero(left)) continue;
        for (size_t b = a; b <= n; ++b) {
            if (b > a && !at[b - 1]) break;
            total.push_back(mul(ctx, {left, power(mip, b - a), P[b]}));
        }
    }
    Expr r = zeta_reduce(expand(add(ctx, total)));
    return period_memo().emplace(key, r).first->second;
}

std::map<std::string, Sum>& fib_memo() {
    static auto& m = *new std::map<std::string, Sum>;
    return m;
}

std::string vkey(const std::vector<Expr>& V) {
    std::string s;
    for (auto& v : V) s += pr(v) + ",";
    return s;
}

// C_u = Reg_{x -> oo} L_u(x) in the fibration basis of V
Sum fibrate(const Word& u, const std::vector<Expr>& V) {
    Context* ctx = C();
    if (u.empty()) return sconst(V.size(), ctx->one());
    std::string key = wkey(u) + "@" + vkey(V);
    auto it = fib_memo().find(key);
    if (it != fib_memo().end()) return it->second;
    check_deadline();
    Sum out;
    if (V.empty()) {
        sadd(out, {}, period(u));
    } else {
        const Expr& z = V[0];
        std::vector<Expr> rest(V.begin() + 1, V.end());
        bool dep = false;
        for (auto& s : u) dep = dep || depends_on(s, z);
        if (!dep) {
            out = prepend_slot(fibrate(u, rest), Word{});
        } else {
            for (auto& [k, e] : reglim(u, z)) sacc(out, sscale(prepend_slot(fibrate(e.w, rest), Word{}), e.c));
            size_t n = u.size();
            for (size_t j = 0; j < n; ++j) {
                Word uj;
                for (size_t i = 0; i < n; ++i)
                    if (i != j) uj.push_back(u[i]);
                std::vector<std::pair<Expr, long>> parts;  // (r, sign): +dlog(u[j-1] - u[j]) - dlog(u[j+1] - u[j])
                if (j >= 1) parts.push_back({sub(u[j - 1], u[j]), 1});
                parts.push_back({sub(j + 1 < n ? u[j + 1] : ctx->zero(), u[j]), -1});
                std::vector<std::pair<Expr, long>> roots;
                for (auto& [r, sg] : parts) {
                    if (zero(r)) continue;
                    for (auto& [tau, e] : dlog_roots(r, z)) roots.push_back({tau, sg * e});
                }
                if (roots.empty()) continue;
                Sum G = fibrate(uj, V);
                for (auto& [kk, t] : G)
                    for (auto& [tau, e] : roots) {
                        auto ws = t.ws;
                        Word w0{tau};
                        w0.insert(w0.end(), ws[0].begin(), ws[0].end());
                        ws[0] = w0;
                        sadd(out, ws, mul(integer(ctx, e), t.c));
                    }
            }
        }
    }
    sclean(out);
    return fib_memo().emplace(key, out).first->second;
}

// ---------------------------------------------------------------- expressions -> fibration form

Sum fib_log(const Expr& P, const std::vector<Expr>& V);

Sum fib_log_irreducible(const Expr& Q, const std::vector<Expr>& V) {
    Context* ctx = C();
    size_t k = 0;
    while (k < V.size() && !depends_on(Q, V[k])) ++k;
    if (k == V.size()) return sconst(V.size(), call(ctx->builtin(Builtin::Log), {Q}, ctx));
    const Expr& z = V[k];
    if (degree(Q, z) != 1)
        throw NotReducible("hyperlog: log of " + ps(Q) + ", which is not linear in " + ps(z) +
                           " (not linearly reducible in this order)");
    auto [b, c0] = linear_parts(Q, z);
    std::vector<Word> ws(V.size());
    if (zero(c0)) {  // log(b z) = log z + log b
        ws[k] = {ctx->zero()};
        Sum S;
        sadd(S, ws, ctx->one());
        sacc(S, fib_log(b, V));
        return S;
    }
    Expr tau = canon(neg(div(c0, b)));
    check_letter(tau, "log");
    ws[k] = {tau};  // log(b z + c0) = log c0 + G(-c0/b; z)
    Sum S;
    sadd(S, ws, ctx->one());
    sacc(S, fib_log(c0, V));
    return S;
}

Sum fib_log(const Expr& P, const std::vector<Expr>& V) {
    Context* ctx = C();
    if (!depends_any(P, V)) return sconst(V.size(), call(ctx->builtin(Builtin::Log), {P}, ctx));
    auto [num, den] = fraction(together(P));
    Sum S;
    for (int side = 0; side < 2; ++side) {
        Expr p = side ? den : num;
        Expr f = factor(p);
        std::vector<Expr> fs = f.kind() == Kind::Mul ? as<MulNode>(f).factors : std::vector<Expr>{f};
        Num content = f.kind() == Kind::Mul ? as<MulNode>(f).coeff : Num(1);
        long sgn = side ? -1 : 1;
        for (auto& g : fs) {
            Expr base = g;
            long m = 1;
            if (g.kind() == Kind::Pow && is_integer_number(as<PowNode>(g).exp)) {
                base = as<PowNode>(g).base;
                m = num_of(as<PowNode>(g).exp).get_si();
            }
            if (is_number(base)) {
                content = content * num_of(base).pow_si(m);
                continue;
            }
            sacc(S, sscale(fib_log_irreducible(base, V), integer(ctx, sgn * m)));
        }
        if (!content.is_real() || content.compare(Num(0)) <= 0)
            throw Contour("hyperlog: log of a product with a negative constant factor (" + ps(P) + ")");
        if (!content.is_one())
            sacc(S, sconst(V.size(), mul(integer(ctx, sgn), call(ctx->builtin(Builtin::Log), {number(ctx, content)}, ctx))));
    }
    return S;
}

Sum spow(const Sum& A, long p, size_t n) {
    Sum r = sconst(n, C()->one());
    for (long i = 0; i < p; ++i) r = smul(r, A);
    return r;
}

// G(w 0^k; e) = sum_j log(e)^j c_j G(w_j; e) with words without trailing zeros: (j, w', c)
std::vector<std::tuple<int, Word, Num>> trailing(const Word& w) {
    size_t n = w.size(), k = 0;
    while (k < n && zero(w[n - 1 - k])) ++k;
    if (k == 0) return {{0, w, Num(1)}};
    if (k == n) {
        Num f(1);
        for (size_t i = 2; i <= n; ++i) f *= Num((long)i);
        return {{(int)n, Word{}, Num(1) / f}};
    }
    std::map<std::string, std::tuple<int, Word, Num>> acc;
    auto put = [&](int j, const Word& u, const Num& c) {
        auto key = std::to_string(j) + ":" + wkey(u);
        auto it = acc.find(key);
        if (it == acc.end()) acc.emplace(key, std::make_tuple(j, u, c));
        else std::get<2>(it->second) = std::get<2>(it->second) + c;
    };
    Word wp(w.begin(), w.end() - 1);
    for (auto& [j, u, c] : trailing(wp)) put(j + 1, u, c);
    WLin sh;
    shuffle_into(Word{C()->zero()}, wp, C()->one(), sh);
    for (auto& [kk, e] : sh) {
        if (wkey(e.w) == wkey(w)) continue;
        Num m = num_of(e.c);
        for (auto& [j, u, c] : trailing(e.w)) put(j, u, -m * c);
    }
    std::vector<std::tuple<int, Word, Num>> out;
    for (auto& [key, t] : acc) {
        Num c = std::get<2>(t) / Num((long)k);
        if (!c.is_zero()) out.emplace_back(std::get<0>(t), std::get<1>(t), c);
    }
    return out;
}

Sum fib_g(const Word& w, const Expr& e, const std::vector<Expr>& V) {
    Context* ctx = C();
    size_t n = V.size();
    Sum S;
    for (auto& [j, wp, c] : trailing(w)) {
        Sum part = sconst(n, number(ctx, c));
        if (j) part = smul(part, spow(fib_log(e, V), j, n));
        if (!wp.empty()) {
            if (zero(sub(wp[0], e))) throw Divergent("hyperlog: G(" + ps(e) + ", ...; " + ps(e) + ") diverges");
            Sum g;
            // directly a hyperlogarithm of a variable in the fibration order?
            size_t k = n;
            for (size_t i = 0; i < n; ++i)
                if (e == V[i]) k = i;
            bool direct = k < n;
            if (direct)
                for (auto& s : wp)
                    for (size_t i = 0; i <= k; ++i) direct = direct && !depends_on(s, V[i]);
            if (direct) {
                std::vector<Word> ws(n);
                ws[k] = wp;
                sadd(g, ws, ctx->one());
                for (auto& s : wp) check_letter(s, "G");
            } else {
                // Moebius x -> x/(e - x): w_s -> w_{s/(e - s)} - w_{-1}
                WLin acc;
                wadd(acc, {}, ctx->one());
                for (auto& s : wp) {
                    WLin next;
                    bool at_e = zero(sub(e, s));
                    Expr b = at_e ? Expr() : canon(div(s, sub(e, s)));
                    for (auto& [kk, t] : acc) {
                        if (!at_e) {
                            Word w1 = t.w;
                            w1.push_back(b);
                            wadd(next, w1, t.c);
                        }
                        Word w2 = t.w;
                        w2.push_back(integer(ctx, -1));
                        wadd(next, w2, neg(t.c));
                    }
                    acc = std::move(next);
                }
                for (auto& [kk, t] : acc) sacc(g, sscale(fibrate(t.w, V), t.c));
            }
            part = smul(part, g);
        }
        sacc(S, part);
    }
    return S;
}

bool transcendental(const Expr& f, const std::vector<Expr>& V) {
    for (const Expr& n : postorder(f))
        if (n.kind() == Kind::Call && depends_any(n, V)) return true;
    return false;
}

Sum to_sum(const Expr& expr, const std::vector<Expr>& V) {
    Context* ctx = C();
    size_t n = V.size();
    Expr e = expand(expr);
    std::vector<std::pair<Num, Expr>> terms;
    if (e.kind() == Kind::Add) {
        auto& a = as<AddNode>(e);
        if (!a.constant.is_zero()) terms.push_back({a.constant, ctx->one()});
        for (size_t i = 0; i < a.terms.size(); ++i) terms.push_back({a.coeffs[i], a.terms[i]});
    } else if (!is_zero(e)) {
        terms.push_back({Num(1), e});
    }
    Sum total;
    for (auto& [k, t] : terms) {
        std::vector<Expr> fs = t.kind() == Kind::Mul ? as<MulNode>(t).factors : std::vector<Expr>{t};
        Num coeff = t.kind() == Kind::Mul ? k * as<MulNode>(t).coeff : k;
        std::vector<Expr> rational{number(ctx, coeff)};
        Sum acc = sconst(n, ctx->one());
        for (auto& f : fs) {
            if (!transcendental(f, V)) { rational.push_back(f); continue; }
            Expr base = f;
            long p = 1;
            if (f.kind() == Kind::Pow && is_integer_number(as<PowNode>(f).exp) && num_of(as<PowNode>(f).exp).compare(Num(0)) > 0) {
                base = as<PowNode>(f).base;
                p = num_of(as<PowNode>(f).exp).get_si();
            }
            if (base.kind() != Kind::Call) throw UnsupportedDomainError("hyperlog: unsupported factor " + ps(f));
            auto& c = as<CallNode>(base);
            Sum F;
            if (c.head->builtin == Builtin::Log && c.args.size() == 1) {
                F = fib_log(c.args[0], V);
            } else if (c.head->special == Special::MPL || c.head->special == Special::HPL) {
                Word w(c.args.begin() + 1, c.args.end());
                long sign = 1;
                if (c.head->special == Special::HPL)
                    for (auto& l : w) {
                        if (is_one(l)) sign = -sign;
                        if (!is_integer_number(l)) throw UnsupportedDomainError("hyperlog: hpl in m-notation");
                    }
                F = sscale(fib_g(w, c.args[0], V), integer(ctx, sign));
            } else if (c.head->builtin == Builtin::PolyLog && c.args.size() == 2 && is_integer_number(c.args[0]) &&
                       num_of(c.args[0]).compare(Num(1)) >= 0) {
                long m = num_of(c.args[0]).get_si();
                Word w((size_t)m - 1, ctx->zero());
                w.push_back(ctx->one());
                F = sscale(fib_g(w, c.args[1], V), integer(ctx, -1));
            } else {
                throw UnsupportedDomainError("hyperlog: the function " + ps(base) +
                                             " is not a logarithm or multiple polylogarithm of rational arguments");
            }
            acc = smul(acc, spow(F, p, n));
        }
        sacc(total, sscale(acc, mul(ctx, rational)));
    }
    sclean(total);
    check_linear(total, V);
    return total;
}

Expr to_expr(const Sum& S, const std::vector<Expr>& V) {
    Context* ctx = C();
    std::vector<Expr> parts;
    for (auto& [k, t] : S) {
        std::vector<Expr> fs{t.c};
        for (size_t i = 0; i < V.size(); ++i) {
            if (t.ws[i].empty()) continue;
            std::vector<Expr> a{V[i]};
            a.insert(a.end(), t.ws[i].begin(), t.ws[i].end());
            fs.push_back(call(ctx->function("mpl", -1), a, ctx));
        }
        parts.push_back(mul(ctx, fs));
    }
    return add(ctx, parts);
}

// ---------------------------------------------------------------- one integration step over (0, oo)

// Phi_{1/z}(w): w_s -> w_{1/s} - w_0 (w_0 -> -w_0), as words in y = 1/z
WLin phi_inv(const Word& w) {
    Context* ctx = C();
    WLin acc;
    wadd(acc, {}, ctx->one());
    for (auto& s : w) {
        WLin next;
        bool z0 = zero(s);
        Expr b = z0 ? Expr() : canon(pow_si(s, -1));
        for (auto& [k, t] : acc) {
            if (!z0) {
                Word w1 = t.w;
                w1.push_back(b);
                wadd(next, w1, t.c);
            }
            Word w2 = t.w;
            w2.push_back(ctx->zero());
            wadd(next, w2, neg(t.c));
        }
        acc = std::move(next);
    }
    return acc;
}

Sum integrate_first(const Sum& S, const std::vector<Expr>& V, bool allow_divergent) {
    Context* ctx = C();
    const Expr& z = V[0];
    std::vector<Expr> rest(V.begin() + 1, V.end());
    struct Group {
        std::vector<Word> ws;
        std::vector<const Term*> terms;
    };
    std::map<std::string, Group> groups;
    for (auto& [k, t] : S) {
        std::vector<Word> rw(t.ws.begin() + 1, t.ws.end());
        auto& g = groups[tkey(rw)];
        g.ws = rw;
        g.terms.push_back(&t);
    }
    Sum out;
    // divergent coefficients, by kind, in the fibration basis of the remaining variables: they must cancel overall
    // (pieces of different groups cancel once their constants are fibrated)
    std::map<std::string, std::pair<std::string, Sum>> divs;
    for (auto& [gk, g] : groups) {
        std::vector<std::pair<RT, Word>> pcs;
        std::vector<std::pair<Expr, Word>> rts;
        for (auto* t : g.terms) rts.push_back({t->c, t->ws[0]});
        prim(rts, z, pcs);
        WLin value;
        std::map<std::string, std::pair<std::string, Expr>> div;  // divergent coefficients by kind and word
        std::map<std::string, Word> div_words;
        auto divadd = [&](const std::string& k, const std::string& desc, const Expr& c) {
            auto it = div.find(k);
            if (it == div.end()) div.emplace(k, std::make_pair(desc, c));
            else it->second.second = add(it->second.second, c);
        };
        for (auto& [r, w] : pcs) {
            // z -> oo: only the polynomial pieces contribute
            if (!r.pole) {
                for (size_t cut = 0; cut <= w.size(); ++cut) {
                    Word w1(w.begin(), w.begin() + (long)cut), w2(w.begin() + (long)cut, w.end());
                    for (auto& [kk, e] : phi_inv(w1))
                        for (auto& [nj, d] : series0(e.w, r.k)) {
                            auto [nn, j] = nj;
                            Expr c = mul(ctx, {r.c, e.c, d});
                            if (nn == r.k && j == 0) wadd(value, w2, c);
                            else if (nn < r.k || j > 0) {
                                std::string dk = "inf:" + std::to_string(r.k - nn) + ":" + std::to_string(j) + ":" + wkey(w2);
                                div_words[dk] = w2;
                                divadd(dk, "z^" + std::to_string(r.k - nn) + " log(z)^" + std::to_string(j) + " at z -> oo", c);
                            }
                        }
                }
            }
            // z -> 0
            if (!r.pole && r.k > 0) continue;
            int m = (r.pole && zero(r.tau)) ? r.k : 0;
            Expr f = r.c;
            if (r.pole && !zero(r.tau)) f = mul(r.c, pow_si(neg(r.tau), -r.k));
            for (auto& [nj, d] : series0(w, m)) {
                auto [nn, j] = nj;
                Expr c = mul(f, d);
                if (nn == m && j == 0) wadd(value, {}, neg(c));
                else if (nn < m || j > 0)
                    divadd("zero:" + std::to_string(m - nn) + ":" + std::to_string(j),
                           "z^-" + std::to_string(m - nn) + " log(z)^" + std::to_string(j) + " at z -> 0", c);
            }
        }
        Sum restw;
        sadd(restw, g.ws, ctx->one());
        if (!allow_divergent)
            for (auto& [k, dc] : div) {
                // the kind is "where:power:log power"; at infinity the constant word w2 follows
                size_t p1 = k.find(':'), p2 = k.find(':', p1 + 1), p3 = k.find(':', p2 + 1);
                std::string kind = k.substr(0, p3 == std::string::npos ? k.size() : p3);
                Word w2 = p3 == std::string::npos ? Word{} : div_words.at(k);
                auto& slot = divs[kind];
                slot.first = dc.first;
                sacc(slot.second, smul(restw, sscale(fibrate(w2, rest), dc.second)));
            }
        wclean(value);
        for (auto& [kk, e] : value) sacc(out, smul(restw, sscale(fibrate(e.w, rest), e.c)));
    }
    for (auto& [k, d] : divs) {
        sclean(d.second);
        if (!d.second.empty())
            throw Divergent("hyperlog: the integral over " + ps(z) + " diverges (" + d.first + ", coefficient " +
                            print_text(to_expr(d.second, rest), "surface") + ")");
    }
    sclean(out);
    check_linear(out, rest);
    return out;
}

bool has_imaginary(const Expr& e) {
    for (const Expr& n : postorder(e)) {
        if (is_number(n) && !num_of(n).is_real()) return true;
        if (n.kind() == Kind::Mul && !as<MulNode>(n).coeff.is_real()) return true;
        if (n.kind() == Kind::Add) {
            auto& a = as<AddNode>(n);
            if (!a.constant.is_real()) return true;
            for (auto& c : a.coeffs)
                if (!c.is_real()) return true;
        }
    }
    return false;
}

// The real part of a coefficient whose transcendental constants and variables are real
Expr real_part(const Expr& c) {
    Context* ctx = C();
    Expr conj = map_bottom_up(c, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        if (is_number(r)) return number(ctx, num_of(r).conj());
        if (r.kind() == Kind::Mul) {
            auto& m = as<MulNode>(r);
            if (m.coeff.is_real()) return r;
            std::vector<Expr> fs = m.factors;
            fs.push_back(number(ctx, m.coeff.conj()));
            return mul(ctx, fs);
        }
        if (r.kind() == Kind::Add) {
            auto& a = as<AddNode>(r);
            std::vector<Expr> ts{number(ctx, a.constant.conj())};
            for (size_t i = 0; i < a.terms.size(); ++i) ts.push_back(mul(number(ctx, a.coeffs[i].conj()), a.terms[i]));
            return add(ctx, ts);
        }
        return r;
    });
    return simp(div(add(c, conj), integer(ctx, 2)));
}

bool numerically_real(const Expr& c) {
    for (int k = 0; k < 2; ++k) {
        auto v = evaluate_arb_doubles(sample_point(c, k), 30);
        if (std::fabs(v.imag_d) > 1e-20 * (1 + std::fabs(v.real_d))) return false;
    }
    return true;
}

// A denominator of the input that vanishes at positive values of the variables must be compensated by the numerator
// (as in log(x)/(x - 1)); otherwise the integral does not exist.
void check_regular(const Expr& f, const std::vector<Expr>& V) {
    Context* ctx = C();
    std::vector<Expr> dens;
    Expr fe = f;
    for (const Expr& n : postorder(fe)) {
        if (n.kind() != Kind::Pow) continue;
        auto& p = as<PowNode>(n);
        if (!is_number(p.exp) || num_of(p.exp).compare(Num(0)) >= 0 || !depends_any(p.base, V)) continue;
        Expr d = factor(fraction(together(p.base)).first);
        for (auto& g : d.kind() == Kind::Mul ? as<MulNode>(d).factors : std::vector<Expr>{d})
            dens.push_back(g.kind() == Kind::Pow ? as<PowNode>(g).base : g);
    }
    auto value = [&](const Expr& e, const ExprMap<Expr>& m) {
        auto v = evaluate_arb_doubles(substitute(e, m), 15);
        return std::hypot(v.real_d, v.imag_d) * (v.real_d < 0 ? -1 : 1);
    };
    for (auto& d : dens) {
        if (is_number(d)) continue;
        Expr ex = expand(d);
        if (ex.kind() != Kind::Add) continue;
        auto& a = as<AddNode>(ex);
        int pos = 0, negc = 0;
        if (!a.constant.is_zero()) (a.constant.is_real() && a.constant.compare(Num(0)) > 0 ? pos : negc)++;
        for (size_t i = 0; i < a.terms.size(); ++i) (a.coeffs[i].is_real() && a.coeffs[i].compare(Num(0)) > 0 ? pos : negc)++;
        if (!pos || !negc) continue;
        std::vector<Expr> syms;
        for (auto& s : free_symbols(f)) syms.push_back(s);
        unsigned long seed = 12345;
        auto rnd = [&] {
            seed = (seed * 1103515245UL + 12345UL) % 2147483648UL;
            return std::exp(6.0 * ((double)seed / 2147483648.0) - 3.0);
        };
        for (int trial = 0; trial < 24; ++trial) {
            std::vector<double> p0, p1;
            for (size_t i = 0; i < syms.size(); ++i) {
                double v = rnd();
                p0.push_back(v);
                p1.push_back(depends_any(syms[i], V) ? rnd() : v);
            }
            auto at = [&](double t) {
                ExprMap<Expr> m;
                for (size_t i = 0; i < syms.size(); ++i)
                    m[syms[i]] = number(ctx, Num((long)std::llround((p0[i] + t * (p1[i] - p0[i])) * 1e15), 1000000000000000UL));
                return m;
            };
            try {
                double lo = 0, hi = 1, vl = value(ex, at(0)), vh = value(ex, at(1));
                if ((vl > 0) == (vh > 0)) continue;
                for (int it = 0; it < 45; ++it) {
                    double mid = 0.5 * (lo + hi);
                    if ((value(ex, at(mid)) > 0) == (vl > 0)) lo = mid;
                    else hi = mid;
                }
                double f1 = std::fabs(value(f, at(lo + 1e-4))), f2 = std::fabs(value(f, at(lo + 1e-6)));
                if (f2 > 3 * f1 && f2 > 1e-8)
                    throw Divergent("hyperlog: the integrand is singular inside the region of integration, at " + ps(d) + " = 0");
                break;
            } catch (const Divergent&) {
                throw;
            } catch (const Error&) {
            }
        }
    }
}

}  // namespace

// ---------------------------------------------------------------- public

Expr fibration_basis(const Expr& expr, const std::vector<Expr>& vars) {
    WOLFSYMB_CITE("Panzer2015HyperInt");
    WOLFSYMB_CITE("Brown2009massless");
    WOLFSYMB_CITE("DuhrDulat2019PolyLogTools");
    std::lock_guard<std::recursive_mutex> lock(mu());
    for (auto& v : vars)
        if (v.kind() != Kind::Symbol) throw UnsupportedDomainError("fibration_basis: the variables must be symbols");
    return to_expr(to_sum(expr, vars), vars);
}

Expr integrate(const Expr& expr, const std::vector<Expr>& integ, const std::vector<Expr>& keep, bool allow_divergent) {
    WOLFSYMB_CITE("Panzer2015HyperInt");
    WOLFSYMB_CITE("Brown2009massless");
    std::lock_guard<std::recursive_mutex> lock(mu());
    std::vector<Expr> V = integ;
    V.insert(V.end(), keep.begin(), keep.end());
    for (auto& v : V)
        if (v.kind() != Kind::Symbol) throw UnsupportedDomainError("hyperint: the variables must be symbols");
    check_regular(expr, integ);
    bool real = !has_imaginary(expr);
    Sum S = to_sum(expr, V);
    for (size_t i = 0; i < integ.size(); ++i) {
        S = integrate_first(S, V, allow_divergent);
        // the total is analytic for positive variables: the half circles around positive letters cancel
        if (real)
            for (auto it = S.begin(); it != S.end();) {
                Term& t = it->second;
                if (!has_imaginary(t.c)) { ++it; continue; }
                // constants at rational points can cancel only numerically (relations unknown to the kernel)
                if (!numerically_real(t.c))
                    throw Contour("hyperlog: the integral over " + ps(V[0]) +
                                  " depends on the contour around a singularity at positive " + ps(V[0]));
                t.c = real_part(t.c);
                it = is_zero(t.c) ? S.erase(it) : std::next(it);
            }
        V.erase(V.begin());
    }
    Expr r = to_expr(S, V);
    return keep.empty() ? zeta_reduce(expand(r)) : r;
}

Expr primitive(const Expr& expr, const Expr& x) {
    WOLFSYMB_CITE("Panzer2015HyperInt");
    std::lock_guard<std::recursive_mutex> lock(mu());
    Context* ctx = C();
    Sum S = to_sum(expr, {x});
    std::vector<Expr> parts;
    for (auto& [k, t] : S) {
        std::vector<std::pair<RT, Word>> pcs;
        prim({{t.c, t.ws[0]}}, x, pcs);
        for (auto& [r, w] : pcs) {
            std::vector<Expr> a{x};
            a.insert(a.end(), w.begin(), w.end());
            parts.push_back(mul(rt_expr(r, x), w.empty() ? ctx->one() : call(ctx->function("mpl", -1), a, ctx)));
        }
    }
    return add(ctx, parts);
}

std::vector<std::pair<Expr, std::vector<Expr>>> primitive_words(const std::vector<std::pair<Expr, std::vector<Expr>>>& terms,
                                                                const Expr& z) {
    std::lock_guard<std::recursive_mutex> lock(mu());
    std::vector<std::pair<RT, Word>> pcs;
    prim(terms, z, pcs);
    std::vector<std::pair<Expr, Word>> out;
    for (auto& [r, w] : pcs) out.push_back({rt_expr(r, z), w});
    return out;
}

std::map<std::pair<int, int>, Expr> word_series(const std::vector<Expr>& w, int order) {
    if (order < 0) return {};
    return series0(w, order);
}

Expr log_constant(const Expr& q) { return log_const(q); }

Expr regularized_g1(const std::vector<Expr>& w) {
    std::lock_guard<std::recursive_mutex> lock(mu());
    return reg_g1(w);
}

Expr g_series(const Expr& expr, const Expr& x, int order) {
    WOLFSYMB_CITE("DuhrDulat2019PolyLogTools");
    WOLFSYMB_CITE("MochUwerWeinzierl2002");
    std::lock_guard<std::recursive_mutex> lock(mu());
    Context* ctx = C();
    Expr lg = call(ctx->builtin(Builtin::Log), {x}, ctx);
    return expand(map_bottom_up(expr, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        if (r.kind() != Kind::Call) return r;
        auto& c = as<CallNode>(r);
        if (c.head->is_derivative() || (c.head->special != Special::MPL && c.head->special != Special::HPL) || !(c.args[0] == x))
            return r;
        Word w(c.args.begin() + 1, c.args.end());
        for (auto& s : w)
            if (depends_on(s, x)) return r;
        long sign = 1;
        if (c.head->special == Special::HPL)
            for (auto& l : w)
                if (is_one(l)) sign = -sign;
        std::vector<Expr> parts;
        for (auto& [kj, d] : series0(w, order)) parts.push_back(mul(ctx, {d, pow_si(x, kj.first), pow_si(lg, kj.second)}));
        Expr s = add(ctx, parts);
        return sign == 1 ? s : neg(s);
    }));
}

}  // namespace wolfsymb::hyperlog
