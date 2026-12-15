#include "hyperlog/dimreg.hpp"

#include <algorithm>
#include <map>
#include <set>

#include "core/cite.hpp"
#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"

namespace wolfsymb::hyperlog {

namespace {

Context* C() { return Context::default_context(); }
std::string ps(const Expr& e) { return print_text(e, "surface"); }

using Support = std::vector<std::vector<long>>;

struct Factor {
    Expr base;  // a polynomial in the variables
    Num a, b;   // exponent a + b eps
    Support sup;
};

struct Integrand {
    Num coeff{1};
    Expr pref;                                 // factors free of the variables
    std::vector<std::pair<Num, Num>> omegas;   // divided by prod (w0 + w1 eps)
    Expr N;                                    // polynomial in the variables and eps
    std::vector<Factor> fs;
};

struct Regulator : Error {
    explicit Regulator(const std::string& m) : Error("UnsupportedDomainError", "E_DIVERGENT", m) {}
};

bool dep(const Expr& e, const std::vector<Expr>& V) {
    for (auto& v : V)
        if (depends_on(e, v)) return true;
    return false;
}

Support support(const Expr& p, const std::vector<Expr>& V) {
    Support s;
    for (auto& [ex, c] : coefficients(p, V)) s.push_back(ex);
    return s;
}

long low(const Support& sup, const std::vector<int>& s) {
    long m = 0;
    bool any = false;
    for (auto& ex : sup) {
        long d = 0;
        for (size_t j = 0; j < s.size(); ++j) d += s[j] * ex[j];
        if (!any || d < m) m = d;
        any = true;
    }
    return m;
}

bool homogeneous(const Support& sup, const std::vector<int>& s) {
    std::vector<int> t = s;
    for (auto& v : t) v = -v;
    return low(sup, s) == -low(sup, t);
}

// E p - m p
Expr euler(const Expr& p, const std::vector<Expr>& V, const std::vector<int>& s, long m) {
    Context* ctx = C();
    std::vector<Expr> parts;
    for (auto& [ex, c] : coefficients(p, V)) {
        long d = -m;
        std::vector<Expr> f{c};
        for (size_t j = 0; j < s.size(); ++j) {
            d += s[j] * ex[j];
            if (ex[j]) f.push_back(pow_si(V[j], ex[j]));
        }
        if (!d) continue;
        f.push_back(integer(ctx, d));
        parts.push_back(mul(ctx, f));
    }
    return expand(add(ctx, parts));
}

Integrand parse_term(const Expr& t, const std::vector<Expr>& V, const Expr& eps) {
    Context* ctx = C();
    Integrand I;
    std::vector<Expr> pref;
    std::vector<Expr> fs{t};
    if (t.kind() == Kind::Mul) {
        fs = as<MulNode>(t).factors;
        I.coeff = as<MulNode>(t).coeff;
    }
    std::map<std::string, Factor> bases;
    auto put = [&](const Expr& b, const Num& a, const Num& c) {
        auto key = print_text(b, "core");
        auto it = bases.find(key);
        if (it == bases.end()) bases.emplace(key, Factor{b, a, c, support(b, V)});
        else { it->second.a = it->second.a + a; it->second.b = it->second.b + c; }
    };
    for (auto& f : fs) {
        if (!dep(f, V)) { pref.push_back(f); continue; }
        Expr base = f;
        Num a(1), b(0);
        if (f.kind() == Kind::Pow) {
            base = as<PowNode>(f).base;
            Expr ex = expand(as<PowNode>(f).exp);
            Expr a0 = expand(replace(ex, eps, ctx->zero()));
            Expr b0 = expand(div(expand(sub(ex, a0)), eps));
            if (!is_number(a0) || !is_number(b0))
                throw UnsupportedDomainError("dimreg: the exponent " + ps(ex) + " is not a number + a number times " + ps(eps));
            a = num_of(a0);
            b = num_of(b0);
        }
        auto [num, den] = fraction(together(base));
        for (int side = 0; side < 2; ++side) {
            Expr g = factor(side ? den : num);
            Num sg(side ? -1 : 1);
            std::vector<Expr> gs{g};
            if (g.kind() == Kind::Mul) {
                gs = as<MulNode>(g).factors;
                if (!as<MulNode>(g).coeff.is_one()) gs.push_back(number(ctx, as<MulNode>(g).coeff));
            }
            for (auto& h : gs) {
                Expr hb = h;
                Num m(1);
                if (h.kind() == Kind::Pow && is_integer_number(as<PowNode>(h).exp)) {
                    hb = as<PowNode>(h).base;
                    m = num_of(as<PowNode>(h).exp);
                }
                Num ea = sg * m * a, eb = sg * m * b;
                if (dep(hb, V)) {
                    for (const Expr& n : postorder(hb))
                        if (n.kind() == Kind::Call && dep(n, V))
                            throw UnsupportedDomainError("dimreg: " + ps(hb) + " is not a polynomial in the variables");
                    put(expand(hb), ea, eb);
                } else {
                    pref.push_back(pow(hb, add(number(ctx, ea), mul(number(ctx, eb), eps))));
                }
            }
        }
    }
    for (auto& [k, f] : bases)
        if (!f.a.is_zero() || !f.b.is_zero()) I.fs.push_back(f);
    I.pref = mul(ctx, pref);
    I.N = ctx->one();
    return I;
}

std::vector<Integrand> parse_sum(const Expr& f, const std::vector<Expr>& V, const Expr& eps) {
    Context* ctx = C();
    std::vector<Integrand> out;
    if (f.kind() == Kind::Add) {
        auto& a = as<AddNode>(f);
        if (!a.constant.is_zero()) throw Regulator("dimreg: the integral of a constant diverges and is not regularised");
        for (size_t i = 0; i < a.terms.size(); ++i) {
            out.push_back(parse_term(a.terms[i], V, eps));
            out.back().coeff = out.back().coeff * a.coeffs[i];
        }
    } else if (!is_zero(f)) {
        out.push_back(parse_term(f, V, eps));
    }
    (void)ctx;
    return out;
}

struct Div {
    std::vector<int> s;
    Num w0, w1;
};

std::vector<Div> divergences(const Integrand& I, const std::vector<Expr>& V, bool first) {
    size_t n = V.size();
    if (n > 12) throw UnsupportedDomainError("dimreg: more than 12 variables");
    Support ns = support(I.N, V);
    std::vector<Div> out;
    long total = 1;
    for (size_t i = 0; i < n; ++i) total *= 3;
    for (long code = 1; code < total; ++code) {
        std::vector<int> s(n);
        long c = code;
        long sum = 0;
        for (size_t i = 0; i < n; ++i) {
            s[i] = (int)(c % 3);
            if (s[i] == 2) s[i] = -1;
            c /= 3;
            sum += s[i];
        }
        Num w0(sum + low(ns, s)), w1(0);
        for (auto& f : I.fs) {
            long m = low(f.sup, s);
            if (!m) continue;
            w0 = w0 + f.a * Num(m);
            w1 = w1 + f.b * Num(m);
        }
        if (w0.compare(Num(0)) > 0) continue;
        out.push_back({s, w0, w1});
        if (first) break;
    }
    return out;
}

std::string describe(const std::vector<int>& s, const std::vector<Expr>& V) {
    std::string z, o;
    for (size_t i = 0; i < s.size(); ++i) {
        if (s[i] > 0) z += (z.empty() ? "" : ", ") + ps(V[i]);
        if (s[i] < 0) o += (o.empty() ? "" : ", ") + ps(V[i]);
    }
    return (z.empty() ? "" : z + " -> 0") + (z.empty() || o.empty() ? "" : ", ") + (o.empty() ? "" : o + " -> oo");
}

// Partial integration in the direction d.s
void reduce(Integrand& I, const std::vector<Expr>& V, const Expr& eps, const Div& d) {
    Context* ctx = C();
    std::vector<size_t> T;
    for (size_t i = 0; i < I.fs.size(); ++i)
        if (!homogeneous(I.fs[i].sup, d.s)) T.push_back(i);
    std::vector<Expr> sum;
    for (size_t i : T) {
        auto& f = I.fs[i];
        std::vector<Expr> p{add(number(ctx, f.a), mul(number(ctx, f.b), eps)), euler(f.base, V, d.s, low(f.sup, d.s)), I.N};
        for (size_t j : T)
            if (j != i) p.push_back(I.fs[j].base);
        sum.push_back(expand(mul(ctx, p)));
    }
    Expr eN = euler(I.N, V, d.s, low(support(I.N, V), d.s));
    if (!is_zero(eN)) {
        std::vector<Expr> p{eN};
        for (size_t j : T) p.push_back(I.fs[j].base);
        sum.push_back(expand(mul(ctx, p)));
    }
    I.N = expand(neg(add(ctx, sum)));
    for (size_t i : T) I.fs[i].a = I.fs[i].a - Num(1);
    I.omegas.push_back({d.w0, d.w1});
    // common factors of the numerator and the bases
    if (is_zero(I.N)) return;
    for (size_t i : T) {
        while (true) {
            Expr g = gcd_poly(I.N, I.fs[i].base);
            if (is_number(g) || !is_number(cancel(div(g, I.fs[i].base)))) break;
            I.N = expand(cancel(div(I.N, I.fs[i].base)));
            I.fs[i].a = I.fs[i].a + Num(1);
        }
    }
}

std::vector<Integrand> regularize(const Expr& f, const std::vector<Expr>& V, const Expr& eps) {
    std::vector<Integrand> out;
    for (auto I : parse_sum(f, V, eps)) {
        for (int step = 0;; ++step) {
            check_deadline();
            if (is_zero(I.N)) break;
            auto ds = divergences(I, V, false);
            if (ds.empty()) break;
            if (step > 200) throw UnsupportedDomainError("dimreg: too many partial integrations");
            for (auto& d : ds)
                if (d.w1.is_zero())
                    throw Regulator("dimreg: the divergence at " + describe(d.s, V) + " is not regularised by " + ps(eps));
            // the worst degree first, then the fewest variables
            auto support_size = [](const Div& d) { return std::count_if(d.s.begin(), d.s.end(), [](int v) { return v != 0; }); };
            size_t b = 0;
            for (size_t i = 1; i < ds.size(); ++i) {
                int c = ds[i].w0.compare(ds[b].w0);
                if (c < 0 || (c == 0 && support_size(ds[i]) < support_size(ds[b]))) b = i;
            }
            reduce(I, V, eps, ds[b]);
        }
        if (!is_zero(I.N)) out.push_back(std::move(I));
    }
    return out;
}

Expr prefactor(const Integrand& I, const Expr& eps) {
    Context* ctx = C();
    std::vector<Expr> p{number(ctx, I.coeff), I.pref};
    for (auto& [w0, w1] : I.omegas) p.push_back(pow_si(add(number(ctx, w0), mul(number(ctx, w1), eps)), -1));
    return mul(ctx, p);
}

}  // namespace

std::vector<Divergence> find_divergences(const Expr& f, const std::vector<Expr>& vars, const Expr& eps) {
    WOLFSYMB_CITE("Panzer2014divergences");
    Context* ctx = C();
    if (f.kind() == Kind::Add) throw UnsupportedDomainError("find_divergences: one product of powers expected");
    Integrand I = parse_term(f, vars, eps);
    std::vector<Divergence> out;
    for (auto& d : divergences(I, vars, false))
        out.push_back({d.s, add(number(ctx, d.w0), mul(number(ctx, d.w1), eps))});
    return out;
}

std::vector<std::pair<Expr, Expr>> dimreg(const Expr& f, const std::vector<Expr>& vars, const Expr& eps) {
    WOLFSYMB_CITE("Panzer2014divergences");
    Context* ctx = C();
    std::vector<std::pair<Expr, Expr>> out;
    for (auto& I : regularize(f, vars, eps)) {
        std::vector<Expr> p{I.N};
        for (auto& g : I.fs) p.push_back(pow(g.base, add(number(ctx, g.a), mul(number(ctx, g.b), eps))));
        out.push_back({prefactor(I, eps), mul(ctx, p)});
    }
    return out;
}

std::vector<Expr> eps_expand(const Expr& f, const std::vector<Expr>& vars, const Expr& eps, int K) {
    Context* ctx = C();
    std::vector<Expr> out((size_t)std::max(K, -1) + 1, ctx->zero());
    for (auto& I : parse_sum(f, vars, eps)) {
        std::vector<Expr> rat, logs, nums{ctx->one()};
        if (depends_on(I.pref, eps)) {
            bool poly = !depends_on(fraction(together(I.pref)).second, eps);
            for (const Expr& n : postorder(I.pref))
                poly = poly && !(n.kind() == Kind::Call && depends_on(n, eps)) &&
                       !(n.kind() == Kind::Pow && depends_on(as<PowNode>(n).exp, eps));
            if (!poly)
                throw UnsupportedDomainError("eps_expand: the factor " + ps(I.pref) + " depends on " + ps(eps) + " only; keep it outside");
            nums.push_back(I.pref);
            I.pref = ctx->one();
        }
        for (auto& g : I.fs) {
            if (!g.a.is_integer())
                throw UnsupportedDomainError("eps_expand: the exponent of " + ps(g.base) + " is not an integer at " + ps(eps) + " = 0");
            if (depends_on(g.base, eps)) {
                if (!g.b.is_zero() || g.a.compare(Num(0)) < 0)
                    throw UnsupportedDomainError("eps_expand: " + ps(g.base) + " depends on " + ps(eps) + " and is not in the numerator");
                nums.push_back(pow_si(g.base, g.a.get_si()));
                continue;
            }
            rat.push_back(pow_si(g.base, g.a.get_si()));
            if (!g.b.is_zero()) logs.push_back(mul(number(ctx, g.b), call(ctx->builtin(Builtin::Log), {g.base}, ctx)));
        }
        Expr R = mul(ctx, rat), lg = add(ctx, logs);
        std::vector<Expr> Nk((size_t)K + 1, ctx->zero());
        for (auto& [ex, c] : coefficients(expand(mul(ctx, nums)), {eps}))
            if (ex[0] <= K) Nk[(size_t)ex[0]] = c;
        for (int k = 0; k <= K; ++k) {
            std::vector<Expr> parts{out[(size_t)k]};
            Num fact(1);
            for (int j = 0; j <= k; ++j) {  // N_(k-j) lg^j/j!
                if (j) fact = fact * Num(j);
                const Expr& Nf = Nk[(size_t)(k - j)];
                if (is_zero(Nf) || (j && is_zero(lg))) continue;
                parts.push_back(mul(ctx, {number(ctx, I.coeff / fact), I.pref, factor(Nf), R, j ? pow_si(lg, j) : ctx->one()}));
            }
            out[(size_t)k] = add(ctx, parts);
        }
    }
    return out;
}

}  // namespace wolfsymb::hyperlog
