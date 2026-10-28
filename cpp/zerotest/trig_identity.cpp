// Trigonometric identity decisions: trig.trig_identity, trig._exp_variables, trig._cyclotomic_zero,
// trig.fourier_constant and trig._constant_value in C++ (see trig_identity.hpp). Mirrors the Python reference step by
// step; a step where the Python code would raise a Python-only exception (KeyError, TypeError) throws zt::Fallback.
#include "zerotest/trig_identity.hpp"

#include <flint/fmpz_poly.h>

#include <functional>
#include <map>
#include <set>
#include <string>
#include <tuple>

#include "expr/ops.hpp"
#include "poly/poly.hpp"
#include "tools/tools.hpp"
#include "tools/trig.hpp"
#include "zerotest/zerotest.hpp"

namespace wolfsymb::zt {

namespace {

Context* dctx() { return Context::default_context(); }
Expr num(long v) { return integer(dctx(), v); }
Expr I_() { return imaginary_unit(dctx()); }
Expr PI() { return constant(dctx(), ConstantId::Pi); }

const std::set<std::string>& trig_names() {
    static const std::set<std::string> s = {"sin", "cos", "tan", "sinh", "cosh", "tanh", "exp",
                                            "sec", "csc", "cot", "sech", "csch", "coth"};
    return s;
}
bool circular(const std::string& n) {
    return n == "sin" || n == "cos" || n == "tan" || n == "sec" || n == "csc" || n == "cot";
}

Expr circular_exp(const std::string& name, const Expr& ep, const Expr& em) {
    Expr I = I_();
    if (name == "sin") return div(sub(ep, em), mul(num(2), I));
    if (name == "cos") return div(add(ep, em), num(2));
    if (name == "tan") return div(sub(ep, em), mul(I, add(ep, em)));
    if (name == "sec") return div(num(2), add(ep, em));
    if (name == "csc") return div(mul(num(2), I), sub(ep, em));
    return div(mul(I, add(ep, em)), sub(ep, em));  // cot
}

Expr hyperbolic_exp(const std::string& name, const Expr& ep, const Expr& em) {
    if (name == "sinh") return div(sub(ep, em), num(2));
    if (name == "cosh") return div(add(ep, em), num(2));
    if (name == "tanh") return div(sub(ep, em), add(ep, em));
    if (name == "sech") return div(num(2), add(ep, em));
    if (name == "csch") return div(num(2), sub(ep, em));
    return div(add(ep, em), sub(ep, em));  // coth
}

// fmpq helpers on the real and imaginary parts of a Gaussian rational number
struct Q {
    fmpq_t v;
    Q() { fmpq_init(v); }
    explicit Q(const fmpq* x) { fmpq_init(v); fmpq_set(v, x); }
    Q(const Q& o) { fmpq_init(v); fmpq_set(v, o.v); }
    Q& operator=(const Q& o) { fmpq_set(v, o.v); return *this; }
    ~Q() { fmpq_clear(v); }
    bool zero() const { return fmpq_is_zero(v); }
};

// int(q * L) for a Fraction q and an integer L: truncation toward zero
Expr trunc_times(const Q& q, const fmpz_t L) {
    fmpz_t t;
    fmpz_init(t);
    fmpz_mul(t, fmpq_numref(q.v), L);
    fmpz_tdiv_q(t, t, fmpq_denref(q.v));
    Expr out = number(dctx(), Num(t));
    fmpz_clear(t);
    return out;
}

// trig._split_term
std::pair<Expr, Expr> split_term(const Expr& t) {
    if (is_number(t)) return {t, Expr()};
    if (t.kind() == Kind::Mul) {
        Expr coef = num(1);
        std::vector<Expr> rest;
        for (auto& f : pargs(t)) {
            if (is_number(f)) coef = mul(coef, f);
            else rest.push_back(f);
        }
        if (rest.empty()) throw Fallback("a product without factors");
        Expr r = rest[0];
        for (size_t i = 1; i < rest.size(); ++i) r = mul(r, rest[i]);
        return {coef, r};
    }
    return {num(1), t};
}

struct Linear {
    std::vector<std::pair<Expr, Expr>> parts;  // (monomial, coefficient) in insertion order, zero ones dropped
    Expr cnst, pic;
};

// trig._linear
Linear linear(const Expr& arg0) {
    Linear out;
    std::vector<std::pair<Expr, Expr>> parts;
    ExprMap<size_t> at;
    Expr cnst = num(0), pic = num(0);
    Expr arg = expand(arg0);
    std::vector<Expr> terms = arg.kind() == Kind::Add ? pargs(arg) : std::vector<Expr>{arg};
    Expr pi = PI();
    for (auto& t : terms) {
        auto [c, m] = split_term(t);
        if (!m) {
            cnst = add(cnst, c);
        } else if (m == pi) {
            pic = add(pic, c);
        } else {
            auto it = at.find(m);
            if (it == at.end()) {
                at[m] = parts.size();
                parts.emplace_back(m, add(num(0), c));
            } else {
                parts[it->second].second = add(parts[it->second].second, c);
            }
        }
    }
    for (auto& [m, c] : parts)
        if (!is_zero_expr(c)) out.parts.emplace_back(m, c);
    out.cnst = cnst;
    out.pic = pic;
    return out;
}

// _gauss: (re, im) of a Gaussian rational number
std::pair<Q, Q> gauss(const Expr& c) {
    if (!is_number(c)) throw Fallback("a coefficient that is not a number");
    return {Q(num_of(c).re()), Q(num_of(c).im())};
}

bool trig_under_binder(const Expr& x, bool inside, std::map<std::pair<const Node*, bool>, bool>& memo) {
    auto key = std::make_pair(x.get(), inside);
    auto it = memo.find(key);
    if (it != memo.end()) return it->second;
    static const std::set<std::string> binders = {"rootSum", "sum", "product", "integrate", "limit", "lam",
                                                  "function"};
    bool in = inside;
    bool out = false;
    if (is_call(x)) {
        const std::string& n = head_name(x);
        if (in && trig_names().count(n)) out = true;
        in = in || binders.count(n);
    }
    if (!out && inner_kind(x))
        for (auto& a : pargs(x))
            if (trig_under_binder(a, in, memo)) { out = true; break; }
    memo[key] = out;
    return out;
}

bool has_imaginary(const Expr& e) {
    for (const Expr& n : postorder(e)) {
        if (n.kind() == Kind::Number && !num_of(n).is_real()) return true;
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

// risch._conj: every Gaussian number conjugated
Expr conj(const Expr& e, ExprMap<Expr>& memo) {
    auto it = memo.find(e);
    if (it != memo.end()) return it->second;
    Expr r;
    if (is_number(e)) {
        r = num_of(e).is_real() ? e : number(e.ctx(), num_of(e).conj());
    } else if (e.kind() == Kind::Constant || e.kind() == Kind::Symbol || !has_args(e)) {
        r = e;
    } else {
        std::vector<Expr> kids;
        for (auto& a : pargs(e)) kids.push_back(conj(a, memo));
        r = from_args(e, kids);
    }
    memo[e] = r;
    return r;
}

// trig._cyclotomic_zero
bool cyclotomic_zero(Expr N, Expr z, fmpz_t m_in) {
    fmpz_t m;
    fmpz_init_set(m, m_in);
    struct Clear { fmpz* p; ~Clear() { fmpz_clear(p); } } clear_m{m};
    if (has_imaginary(N)) {
        if (fmpz_fdiv_ui(m, 4) != 0) {
            Expr w = symbol(dctx(), "wsCycloW");
            ExprMap<Expr> map;
            map[z] = pow(w, num(2));
            N = substitute(N, map);
            z = w;
            fmpz_mul_ui(m, m, 2);
        }
        Expr x = expand(N);
        ExprMap<Expr> memo;
        Expr c = conj(x, memo);
        Expr re = together(div(add(x, c), num(2)));
        Expr im = together(div(sub(x, c), mul(num(2), I_())));
        fmpz_t q;
        fmpz_init(q);
        fmpz_fdiv_q_ui(q, m, 4);
        Expr zq = pow(z, number(dctx(), Num(q)));
        fmpz_clear(q);
        N = expand(add(re, mul(zq, im)));
    }
    if (!fmpz_fits_si(m) || fmpz_cmp_ui(m, 1u << 20) > 0) throw Fallback("cyclotomic order");
    fmpz_poly_t phi;
    fmpz_poly_init(phi);
    fmpz_poly_cyclotomic(phi, fmpz_get_ui(m));
    long D = fmpz_poly_degree(phi);
    std::vector<Expr> ph;
    for (long j = 0; j <= D; ++j) {
        fmpz_t c;
        fmpz_init(c);
        fmpz_poly_get_coeff_fmpz(c, phi, j);
        ph.push_back(number(dctx(), Num(c)));
        fmpz_clear(c);
    }
    fmpz_poly_clear(phi);
    std::map<long, Expr> acc;
    bool has_z = false;
    for (auto& s : free_symbols(N))
        if (s == z) has_z = true;
    if (has_z) {
        for (auto& [k, c] : coefficients(expand(N), {z})) acc[k[0]] = c;
    } else {
        acc[0] = N;
    }
    if (acc.empty()) throw std::invalid_argument("max() arg is an empty sequence");
    long top = acc.rbegin()->first;
    for (long k = top; k >= D; --k) {
        auto it = acc.find(k);
        if (it == acc.end()) continue;
        Expr c = it->second;
        acc.erase(it);
        for (long j = 0; j < D; ++j) {
            if (is_zero_expr(ph[j])) continue;
            auto jt = acc.find(k - D + j);
            Expr prev = jt == acc.end() ? num(0) : jt->second;
            acc[k - D + j] = sub(prev, mul(ph[j], c));
        }
    }
    for (auto& [k, v] : acc)
        if (!is_zero_expr(together(v))) return false;
    return true;
}

struct DenKey {
    Expr m;
    char kind;
    bool operator<(const DenKey& o) const {
        if (m.get() != o.m.get()) return m.get() < o.m.get();
        return kind < o.kind;
    }
};

}  // namespace

// ------------------------------------------------------------------------------------------------ _exp_variables

Expr exp_variables(const Expr& e, Expr* pi_var, long* pi_den) {
    {
        std::map<std::pair<const Node*, bool>, bool> memo;
        if (trig_under_binder(e, false, memo)) return Expr();
    }
    ExprMap<Linear> lin_memo;
    auto lin = [&](const Expr& a) -> const Linear& {
        auto it = lin_memo.find(a);
        if (it != lin_memo.end()) return it->second;
        return lin_memo.emplace(a, linear(a)).first->second;
    };
    // the (name, argument) pairs, preorder over distinct subtrees
    std::vector<std::pair<std::string, Expr>> args;
    {
        ExprSet visited;
        std::vector<Expr> stack{e};
        while (!stack.empty()) {
            Expr x = stack.back();
            stack.pop_back();
            if (!visited.insert(x).second) continue;
            if (is_call(x) && trig_names().count(head_name(x)) && as<CallNode>(x).args.size() == 1)
                args.emplace_back(head_name(x), as<CallNode>(x).args[0]);
            if (inner_kind(x)) {
                auto kids = pargs(x);
                for (size_t i = kids.size(); i-- > 0;) stack.push_back(kids[i]);
            }
        }
    }
    if (args.empty()) return Expr();
    // denominators per (monomial, direction), in insertion order
    std::vector<DenKey> order;
    std::map<DenKey, fmpz*> dens;
    std::vector<fmpz*> owned;
    struct Free {
        std::vector<fmpz*>& v;
        ~Free() { for (fmpz* p : v) { fmpz_clear(p); delete[] p; } }
    } free_dens{owned};
    auto note = [&](const Expr& m, char kind, const fmpq_t q) {
        DenKey key{m, kind};
        auto it = dens.find(key);
        if (it == dens.end()) {
            fmpz* L = new fmpz[1];
            fmpz_init_set_ui(L, 1);
            owned.push_back(L);
            it = dens.emplace(key, L).first;
            order.push_back(key);
        }
        fmpz_lcm(it->second, it->second, fmpq_denref(q));
    };
    Expr one = num(1), pi = PI();
    for (auto& [name, arg] : args) {
        const Linear& L = lin(arg);
        bool trig = circular(name);
        std::vector<std::pair<Expr, Expr>> items = L.parts;
        if (!is_zero_expr(L.cnst)) items.emplace_back(one, L.cnst);
        for (auto& [m, c] : items) {
            auto [re_c, im_c] = gauss(c);
            Q er, ei;
            if (trig) { fmpq_neg(er.v, im_c.v); ei = re_c; } else { er = re_c; ei = im_c; }
            if (!er.zero()) note(m, 'w', er.v);
            if (!ei.zero()) note(m, 'z', ei.v);
        }
        if (!is_zero_expr(L.pic)) {
            auto [re_p, im_p] = gauss(L.pic);
            Q er, ei;
            if (trig) { fmpq_neg(er.v, im_p.v); ei = re_p; } else { er = re_p; ei = im_p; }
            if (!er.zero()) note(pi, 'w', er.v);
            if (!ei.zero()) {
                Q t;
                fmpq_mul_si(t.v, ei.v, 2);
                if (!fmpz_is_one(fmpq_denref(t.v))) note(pi, 'z', ei.v);
            }
        }
    }
    // square roots of 2, 3, 5 next to constants cos(q pi)
    ExprMap<std::pair<long, Q>> rads;
    if (dens.count(DenKey{pi, 'z'})) {
        static const std::set<std::string> bases = {"2", "3", "5", "6", "10", "15", "30"};
        std::vector<Expr> stack{e};
        while (!stack.empty()) {
            Expr x = stack.back();
            stack.pop_back();
            if (x.kind() == Kind::Pow && is_number(as<PowNode>(x).base) && is_number(as<PowNode>(x).exp)) {
                const Num& b = num_of(as<PowNode>(x).base);
                const Num& q = num_of(as<PowNode>(x).exp);
                if (b.is_integer() && bases.count(b.to_string()) && q.is_real() &&
                    fmpz_equal_ui(fmpq_denref(q.re()), 2))
                    rads[x] = {b.get_si(), Q(q.re())};
            }
            if (inner_kind(x))
                for (auto& a : pargs(x)) stack.push_back(a);
        }
        // the scan order does not matter: only the set of notes below
        std::vector<std::pair<long, Q>> vals;
        for (auto& [x, v] : rads) vals.push_back(v);
        for (auto& [b, q] : vals) {
            for (long p : {2L, 3L, 5L}) {
                if (b % p) continue;
                fmpq_t t;
                fmpq_init(t);
                fmpq_set_si(t, 1, p == 2 ? 4 : p == 3 ? 6 : 5);
                note(pi, 'z', t);
                fmpq_clear(t);
            }
        }
    }
    std::set<std::string> taken;
    for (auto& s : free_symbols(e)) taken.insert(as<SymbolNode>(s).name);
    std::map<DenKey, Expr> var;
    long k = 0;
    for (auto& key : order) {
        while (taken.count("tz" + std::to_string(k))) ++k;
        var[key] = symbol(dctx(), "tz" + std::to_string(k));
        ++k;
    }
    if (pi_var && var.count(DenKey{pi, 'z'})) {
        *pi_var = var[DenKey{pi, 'z'}];
        fmpz* L = dens[DenKey{pi, 'z'}];
        if (!fmpz_fits_si(L)) throw Fallback("pi denominator");
        *pi_den = fmpz_get_si(L);
    }
    auto lookup = [&](const Expr& m, char kind) -> std::pair<Expr, fmpz*> {
        DenKey key{m, kind};
        auto it = dens.find(key);
        if (it == dens.end()) throw Fallback("KeyError in _exp_variables");
        return {var[key], it->second};
    };
    auto E = [&](const Expr& beta) -> Expr {
        Linear L = lin(beta);
        Expr out = num(1);
        std::vector<std::pair<Expr, Expr>> items = L.parts;
        if (!is_zero_expr(L.cnst)) items.emplace_back(one, L.cnst);
        for (auto& [m, c] : items) {
            auto [re_c, im_c] = gauss(c);
            for (int pass = 0; pass < 2; ++pass) {
                const Q& q = pass == 0 ? re_c : im_c;
                if (q.zero()) continue;
                auto [v, Ld] = lookup(m, pass == 0 ? 'w' : 'z');
                out = mul(out, pow(v, trunc_times(q, Ld)));
            }
        }
        if (!is_zero_expr(L.pic)) {
            auto [re_p, im_p] = gauss(L.pic);
            if (!re_p.zero()) {
                auto [v, Ld] = lookup(pi, 'w');
                out = mul(out, pow(v, trunc_times(re_p, Ld)));
            }
            if (!im_p.zero()) {
                Q t;
                fmpq_mul_si(t.v, im_p.v, 2);
                if (fmpz_is_one(fmpq_denref(t.v))) {
                    long r = fmpz_fdiv_ui(fmpq_numref(t.v), 4);
                    Expr I = I_();
                    Expr unit = r == 0 ? num(1) : r == 1 ? I : r == 2 ? num(-1) : neg(I);
                    out = mul(out, unit);
                } else {
                    auto [v, Ld] = lookup(pi, 'z');
                    out = mul(out, pow(v, trunc_times(im_p, Ld)));
                }
            }
        }
        return out;
    };
    ExprMap<Expr> memo;
    std::function<Expr(const Expr&)> walk = [&](const Expr& x) -> Expr {
        auto it = memo.find(x);
        if (it != memo.end()) return it->second;
        Expr out;
        auto rt = rads.find(x);
        if (rt != rads.end()) {
            long b = rt->second.first;
            const Q& q = rt->second.second;
            Expr root = num(1);
            for (long p : {2L, 3L, 5L}) {
                if (b % p) continue;
                Expr c = div(PI(), num(p == 2 ? 4 : p == 3 ? 6 : 5));
                Expr I = I_();
                Expr r = add(E(mul(I, c)), E(mul(neg(I), c)));
                root = mul(root, p != 5 ? r : sub(mul(num(2), r), num(1)));
            }
            // k = int(q * 2); b^((k - 1) // 2)
            fmpz_t kk;
            fmpz_init(kk);
            fmpz_mul_ui(kk, fmpq_numref(q.v), 2);
            fmpz_tdiv_q(kk, kk, fmpq_denref(q.v));
            fmpz_sub_ui(kk, kk, 1);
            fmpz_fdiv_q_ui(kk, kk, 2);
            Expr ex = number(dctx(), Num(kk));
            fmpz_clear(kk);
            out = mul(pow(num(b), ex), root);
        } else if (is_call(x) && trig_names().count(head_name(x)) && as<CallNode>(x).args.size() == 1) {
            const Expr& a = as<CallNode>(x).args[0];
            const std::string& name = head_name(x);
            if (circular(name)) {
                Expr I = I_();
                out = circular_exp(name, E(mul(I, a)), E(mul(neg(I), a)));
            } else if (name == "exp") {
                out = E(a);
            } else {
                out = hyperbolic_exp(name, E(a), E(neg(a)));
            }
        } else if (has_args(x) && inner_kind(x)) {
            std::vector<Expr> kids;
            for (auto& a : pargs(x)) kids.push_back(walk(a));
            out = from_args(x, kids);
        } else {
            out = x;
        }
        memo[x] = out;
        return out;
    };
    return walk(e);
}

// ------------------------------------------------------------------------------------------------ trig_identity

Tri trig_identity(const Expr& d) {
    if (is_zero_expr(d)) return Tri::True;
    if (d.ctx() != dctx()) throw Fallback("context");
    if (point_nonzero(d)) return Tri::None;
    Expr f = trig_reduce_fourier(d);
    if (f && is_zero_expr(f)) return Tri::True;
    if (is_zero_expr(together(d))) return Tri::True;
    Expr z;
    long L = 0;
    Expr r = exp_variables(d, &z, &L);
    if (!r) return Tri::None;
    try {
        Expr t = together(r);
        if (is_zero_expr(t)) return Tri::True;
        if (z) {
            fmpz_t m;
            fmpz_init_set_si(m, 2 * L);
            bool ok;
            try {
                ok = cyclotomic_zero(numerator(t), z, m);
            } catch (...) {
                fmpz_clear(m);
                throw;
            }
            fmpz_clear(m);
            return ok ? Tri::True : Tri::None;
        }
        return Tri::None;
    } catch (const Fallback&) {
        throw;   // the cyclotomic order is outside the ported range: the Python reference decides
    }
    ZT_CATCH_ALL(return Tri::None)
}

// ------------------------------------------------------------------------------------------------ Fourier constants

FourierConstant fourier_constant_core(const Expr& e) {
    Expr f = trig_reduce_fourier(e);
    if (!f) {
        auto [n, d] = fraction(e);
        if (is_number(d)) return {};
        Expr fn = trig_reduce_fourier(n), fd = trig_reduce_fourier(d);
        if (!fn || !fd || is_zero_expr(fd)) return {};
        f = together(div(fn, fd));
    }
    if (is_number(f)) {
        if (!num_of(f).is_real()) throw Fallback("to_python of a complex constant");
        return {1, f};
    }
    if (!free_symbols(f).empty()) return {2, Expr()};
    return {};
}

FourierConstant fourier_constant(const Expr& e) {
    std::vector<std::string> hs;
    if (!head_names(e, hs) || hs.empty()) return {};
    for (auto& h : hs)
        if (h != "sin" && h != "cos") return {};
    return fourier_constant_core(e);
}

Expr constant_value(const Expr& e) {
    std::vector<Expr> syms = free_symbols(e);
    if (syms.empty()) return Expr();
    if (e.ctx() != dctx()) throw Fallback("context");
    if (fourier_constant(e).kind == 2 || point_nonconstant(e)) return Expr();
    Context* c = dctx();
    std::vector<Expr> points = {div(PI(), num(3)), div(PI(), num(4)), number(c, Num(1, 3))};
    for (auto& pt : points) {
        Expr v;
        try {
            ExprMap<Expr> map;
            for (auto& s : syms) map[s] = pt;
            v = together(substitute(e, map));
        }
        ZT_CATCH_ALL(continue)
        if (!free_symbols(v).empty()) continue;
        bool call = false;
        for (const Expr& n : postorder(v))
            if (n.kind() == Kind::Call) { call = true; break; }
        if (call) continue;
        return trig_identity(sub(e, v)) == Tri::True ? v : Expr();
    }
    return Expr();
}

}  // namespace wolfsymb::zt
