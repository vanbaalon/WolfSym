#include "tools/trig.hpp"

#include <algorithm>
#include <functional>
#include <map>
#include <vector>

#include <flint/fmpz.h>
#include <flint/ulong_extras.h>

#include "expr/ops.hpp"
#include "poly/poly.hpp"

namespace wolfsymb {

namespace {

struct ExprLess {
    bool operator()(const Expr& a, const Expr& b) const { return compare(a, b) < 0; }
};

// (coefficient, term) pairs of an additive expression; the numeric constant separately.
void additive_terms(const Expr& e, Num& constant, std::vector<std::pair<Num, Expr>>& out) {
    constant = Num(0);
    out.clear();
    if (e.kind() == Kind::Add) {
        const auto& a = as<AddNode>(e);
        constant = a.constant;
        for (size_t i = 0; i < a.terms.size(); ++i) out.push_back({a.coeffs[i], a.terms[i]});
    } else if (is_number(e)) {
        constant = num_of(e);
    } else if (e.kind() == Kind::Mul) {
        const auto& m = as<MulNode>(e);  // coefficient times the product of its factors (canonical: a single factor alone)
        out.push_back({m.coeff, m.factors.size() == 1 ? m.factors[0] : make_mul_l0(e.ctx(), Num(1), m.factors)});
    } else {
        out.push_back({Num(1), e});
    }
}

// The factors of a term (a Mul with coefficient 1, or a single factor).
std::vector<Expr> factors_of(const Expr& t) {
    if (t.kind() == Kind::Mul) return as<MulNode>(t).factors;
    return {t};
}

bool is_call(const Expr& e, Builtin b) {
    return e.kind() == Kind::Call && as<CallNode>(e).head->builtin == b && as<CallNode>(e).args.size() == 1;
}

bool has_transcendental(const Expr& e) {
    if (e.kind() == Kind::Call) {
        Builtin b = as<CallNode>(e).head->builtin;
        if (b == Builtin::Sin || b == Builtin::Cos || b == Builtin::Tan || b == Builtin::Exp || b == Builtin::Sinh ||
            b == Builtin::Cosh || b == Builtin::Tanh)
            return true;
    }
    for (const Expr& c : children(e))
        if (has_transcendental(c)) return true;
    return false;
}

// arg = sum c_m * m + constant (+ c_pi * pi): the monomials with their coefficients.
bool linear_parts(const Expr& arg, std::vector<std::pair<Expr, Num>>& parts, Num& constant, Num& pic) {
    std::vector<std::pair<Num, Expr>> terms;
    additive_terms(expand(arg), constant, terms);
    parts.clear();
    pic = Num(0);
    for (auto& [c, m] : terms) {
        if (m.kind() == Kind::Constant && as<ConstantNode>(m).id == ConstantId::Pi) pic = pic + c;
        else parts.push_back({m, c});
    }
    return true;
}

Num binom(long k, long j) {
    fmpz_t b;
    fmpz_init(b);
    fmpz_bin_uiui(b, (ulong)k, (ulong)j);
    Num r(b);
    fmpz_clear(b);
    return r;
}

}  // namespace

Expr trig_reduce_fourier(const Expr& input) {
    Context* ctx = input.ctx();
    Expr e = expand(input);
    Num constant;
    std::vector<std::pair<Num, Expr>> terms;
    additive_terms(e, constant, terms);
    struct Factor {
        bool is_sin;
        std::vector<std::pair<Expr, Num>> freq;
        long power;
    };
    struct Term {
        Num coef;
        Expr rest;
        std::vector<Factor> spec;
    };
    std::vector<Term> ts;
    std::map<Expr, size_t, ExprLess> atom_index;
    for (auto& [c, body] : terms) {
        Term t{c, ctx->one(), {}};
        std::vector<Expr> rest;
        for (const Expr& f : factors_of(body)) {
            Expr base = f;
            long k = 1;
            if (f.kind() == Kind::Pow) {
                const auto& p = as<PowNode>(f);
                base = p.base;
                if (!is_number(p.exp) || !num_of(p.exp).fits_si()) return Expr();
                k = num_of(p.exp).get_si();
            }
            if (is_call(base, Builtin::Sin) || is_call(base, Builtin::Cos)) {
                if (k <= 0 || k > 4096) return Expr();
                std::vector<std::pair<Expr, Num>> parts;
                Num cst, pic;
                linear_parts(as<CallNode>(base).args[0], parts, cst, pic);
                if (!cst.is_zero() || !pic.is_zero() || parts.empty()) return Expr();
                for (auto& [m, q] : parts) {
                    if (!q.is_real()) return Expr();
                    atom_index.emplace(m, 0);
                }
                t.spec.push_back(Factor{is_call(base, Builtin::Sin), parts, k});
            } else {
                if (has_transcendental(f)) return Expr();
                rest.push_back(f);
            }
        }
        if (!rest.empty()) t.rest = mul(ctx, rest);
        ts.push_back(std::move(t));
    }
    if (atom_index.empty()) return Expr();
    std::vector<Expr> atoms;
    for (auto& [m, i] : atom_index) {
        i = atoms.size();
        atoms.push_back(m);
    }
    const size_t n = atoms.size();
    // Integer frequencies: atom i scaled by the lcm of its denominators.
    std::vector<long> denom(n, 1);
    for (const Term& t : ts)
        for (const Factor& f : t.spec)
            for (auto& [m, q] : f.freq) {
                long d = fmpz_get_si(fmpq_denref(q.re()));
                long& s = denom[atom_index[m]];
                long g = n_gcd((ulong)s, (ulong)d);
                s = s / g * d;
            }
    using Freq = std::vector<long>;
    using Dict = std::map<Freq, Num>;
    auto mul_dict = [](const Dict& A, const Dict& B) {
        Dict out;
        for (auto& [fa, ca] : A)
            for (auto& [fb, cb] : B) {
                Freq f(fa.size());
                for (size_t i = 0; i < f.size(); ++i) f[i] = fa[i] + fb[i];
                Num c = ca * cb;
                auto it = out.find(f);
                if (it == out.end()) out.emplace(std::move(f), std::move(c));
                else it->second = it->second + c;
            }
        for (auto it = out.begin(); it != out.end();) it = it->second.is_zero() ? out.erase(it) : std::next(it);
        return out;
    };
    std::map<std::pair<Freq, Expr>, Num, std::function<bool(const std::pair<Freq, Expr>&, const std::pair<Freq, Expr>&)>> total(
        [](const auto& a, const auto& b) {
            if (a.first != b.first) return a.first < b.first;
            return compare(a.second, b.second) < 0;
        });
    const Num half(1, 2), i_unit = Num::imaginary_unit();
    for (const Term& t : ts) {
        Dict D{{Freq(n, 0), Num(1)}};
        for (const Factor& f : t.spec) {
            Freq v(n, 0);
            for (auto& [m, q] : f.freq) {
                size_t i = atom_index[m];
                Num s = q * Num(denom[i]);
                v[i] = s.get_si();
            }
            // cos^k = 2^-k sum_j C(k,j) e^{i(k-2j)v}; sin^k = (2i)^-k sum_j (-1)^j C(k,j) e^{i(k-2j)v}
            Num pre(1);
            for (long r = 0; r < f.power; ++r) pre = pre * (f.is_sin ? half / i_unit : half);
            Dict F;
            for (long j = 0; j <= f.power; ++j) {
                Freq w(n);
                for (size_t i = 0; i < n; ++i) w[i] = (f.power - 2 * j) * v[i];
                Num c = pre * binom(f.power, j);
                if (f.is_sin && (j & 1)) c = -c;
                auto it = F.find(w);
                if (it == F.end()) F.emplace(std::move(w), std::move(c));
                else it->second = it->second + c;
            }
            D = mul_dict(D, F);
        }
        for (auto& [f, c] : D) {
            auto key = std::make_pair(f, t.rest);
            auto it = total.find(key);
            Num v = c * t.coef;
            if (it == total.end()) total.emplace(std::move(key), std::move(v));
            else it->second = it->second + v;
        }
    }
    std::vector<Expr> pieces;
    if (!constant.is_zero()) pieces.push_back(number(ctx, constant));
    std::map<std::pair<Freq, Expr>, bool, decltype(total.key_comp())> done(total.key_comp());
    for (auto& [key, cp0] : total) {
        if (done.count(key)) continue;
        Freq f = key.first, g(n);
        for (size_t i = 0; i < n; ++i) g[i] = -f[i];
        auto gkey = std::make_pair(g, key.second);
        done[key] = true;
        done[gkey] = true;
        Num cp = cp0, cm(0);
        bool zero_freq = f == g;
        if (!zero_freq) {
            auto it = total.find(gkey);
            if (it != total.end()) cm = it->second;
        }
        if (zero_freq) {
            if (!cp.is_zero()) pieces.push_back(mul(number(ctx, cp), key.second));
            continue;
        }
        size_t lead = 0;
        while (f[lead] == 0) ++lead;
        if (f[lead] < 0) {
            std::swap(f, g);
            std::swap(cp, cm);
        }
        std::vector<Expr> phi_terms;
        for (size_t i = 0; i < n; ++i)
            if (f[i]) phi_terms.push_back(scale(Num(f[i], (unsigned long)denom[i]), atoms[i]));
        Expr phi = add(ctx, phi_terms);
        Num ccos = cp + cm, csin = i_unit * (cp - cm);
        if (!ccos.is_zero())
            pieces.push_back(mul(ctx, {number(ctx, ccos), call(ctx->builtin(Builtin::Cos), {phi}, ctx), key.second}));
        if (!csin.is_zero())
            pieces.push_back(mul(ctx, {number(ctx, csin), call(ctx->builtin(Builtin::Sin), {phi}, ctx), key.second}));
    }
    return add(ctx, pieces);
}

Expr exp_to_trig(const Expr& input) {
    Context* ctx = input.ctx();
    Expr e = expand(input);
    Num constant;
    std::vector<std::pair<Num, Expr>> terms;
    additive_terms(e, constant, terms);
    const Num i_unit = Num::imaginary_unit();
    struct Group {
        Expr phi, body;
        Num cp, cm;
    };
    auto less = [](const std::pair<Expr, Expr>& a, const std::pair<Expr, Expr>& b) {
        int c = compare(a.first, b.first);
        return c != 0 ? c < 0 : compare(a.second, b.second) < 0;
    };
    std::map<std::pair<Expr, Expr>, std::pair<Num, Num>, decltype(less)> groups(less);
    std::vector<Expr> others;
    if (!constant.is_zero()) others.push_back(number(ctx, constant));
    for (auto& [c, body] : terms) {
        std::vector<Expr> fs = factors_of(body), rest;
        Expr phase;
        int sign = 0;
        for (const Expr& f : fs) {
            if (!phase && is_call(f, Builtin::Exp)) {
                std::vector<std::pair<Expr, Num>> parts;
                Num cst, pic;
                linear_parts(as<CallNode>(f).args[0], parts, cst, pic);
                // exp(a + i phi) with a, phi real Q-linear combinations of atoms (and pi) plus rational
                // constants: the factor exp(a) stays, exp(i phi) becomes cos(phi) + i sin(phi)
                auto part_of = [](const Num& q, bool imag) {
                    fmpq_t r;
                    fmpq_init(r);
                    fmpq_set(r, imag ? q.im() : q.re());
                    Num out = Num::take_real(r);
                    fmpq_clear(r);
                    return out;
                };
                if (!pic.is_zero()) parts.push_back({wolfsymb::constant(ctx, ConstantId::Pi), pic});
                std::vector<std::pair<Expr, Num>> im_parts;
                std::vector<Expr> re_terms;
                for (auto& [m, q] : parts) {
                    if (!fmpq_is_zero(q.re())) re_terms.push_back(scale(part_of(q, false), m));
                    if (!fmpq_is_zero(q.im())) im_parts.push_back({m, part_of(q, true)});
                }
                Num cre = part_of(cst, false), cim = part_of(cst, true);
                if (im_parts.empty() && cim.is_zero()) {
                    rest.push_back(f);
                    continue;
                }
                // orientation: the first atom (canonical order), else the constant, has a positive coefficient
                std::sort(im_parts.begin(), im_parts.end(), [](auto& a, auto& b) { return compare(a.first, b.first) < 0; });
                sign = (im_parts.empty() ? fmpq_sgn(cim.re()) : fmpq_sgn(im_parts[0].second.re())) > 0 ? 1 : -1;
                std::vector<Expr> ps;
                if (!cim.is_zero()) ps.push_back(number(ctx, sign > 0 ? cim : -cim));
                for (auto& [m, q] : im_parts) ps.push_back(scale(sign > 0 ? q : -q, m));
                phase = add(ctx, ps);
                if (!cre.is_zero()) re_terms.push_back(number(ctx, cre));
                if (!re_terms.empty()) rest.push_back(call(ctx->builtin(Builtin::Exp), {add(ctx, re_terms)}, ctx));
                continue;
            }
            rest.push_back(f);
        }
        if (!phase) {
            others.push_back(scale(c, body));
            continue;
        }
        Expr b = rest.empty() ? ctx->one() : mul(ctx, rest);
        auto& g = groups[{phase, b}];
        if (sign > 0) g.first = g.first + c;
        else g.second = g.second + c;
    }
    for (auto& [key, cs] : groups) {
        const auto& [cp, cm] = cs;
        Num ccos = cp + cm, csin = i_unit * (cp - cm);
        if (!ccos.is_zero())
            others.push_back(mul(ctx, {number(ctx, ccos), call(ctx->builtin(Builtin::Cos), {key.first}, ctx), key.second}));
        if (!csin.is_zero())
            others.push_back(mul(ctx, {number(ctx, csin), call(ctx->builtin(Builtin::Sin), {key.first}, ctx), key.second}));
    }
    return add(ctx, others);
}

}  // namespace wolfsymb
