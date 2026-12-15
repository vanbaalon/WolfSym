#include "polylog/svgpl.hpp"

#include <functional>
#include <map>
#include <mutex>

#include "core/cite.hpp"
#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "hyperlog/hyperlog.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "mzv/svmzv.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"
#include "polylog/polylog.hpp"
#include "polylog/svhpl.hpp"

namespace wolfsymb {

namespace {

using Word = std::vector<Expr>;

struct Divergent : Error {
    explicit Divergent(const std::string& m) : Error("UnsupportedDomainError", "E_DIVERGENT", m) {}
};

std::recursive_mutex& mu() {
    static auto& m = *new std::recursive_mutex;
    return m;
}

Context* C() { return Context::default_context(); }
std::string pr(const Expr& e) { return print_text(e, "core"); }
std::string ps(const Expr& e) { return print_text(e, "surface"); }

Expr canon(const Expr& e) { return is_number(e) || e.kind() == Kind::Symbol ? e : cancel(together(e)); }
bool zero(const Expr& e) { return is_zero(e) || is_zero(canon(e)); }
bool is1(const Expr& e) { return is_one(e) || zero(sub(e, C()->one())); }

std::string key(const Word& w) {
    std::string s;
    for (auto& l : w) s += pr(l) + "|";
    return s;
}

Expr simp(const Expr& c) {
    if (is_zero(c) || is_number(c)) return c;
    for (const Expr& n : postorder(c))
        if (n.kind() == Kind::Pow && !is_number(as<PowNode>(n).base) &&
            (!is_number(as<PowNode>(n).exp) || num_of(as<PowNode>(n).exp).compare(Num(0)) < 0))
            return cancel(together(c));
    return zeta_reduce(expand(c));
}

struct LE {
    Word w;
    Expr c;
};
using Lin = std::map<std::string, LE>;

void ladd(Lin& L, const Word& w, const Expr& c) {
    if (is_zero(c)) return;
    auto k = key(w);
    auto it = L.find(k);
    if (it == L.end()) L.emplace(k, LE{w, c});
    else it->second.c = add(it->second.c, c);
}

void lclean(Lin& L) {
    for (auto it = L.begin(); it != L.end();) {
        it->second.c = simp(it->second.c);
        it = is_zero(it->second.c) ? L.erase(it) : std::next(it);
    }
}

void shuffle_into(const Word& a, const Word& b, const Expr& c, Lin& out) {
    Word cur;
    std::function<void(size_t, size_t)> rec = [&](size_t i, size_t j) {
        if (i == a.size() && j == b.size()) { ladd(out, cur, c); return; }
        if (i < a.size()) { cur.push_back(a[i]); rec(i + 1, j); cur.pop_back(); }
        if (j < b.size()) { cur.push_back(b[j]); rec(i, j + 1); cur.pop_back(); }
    };
    rec(0, 0);
}

Word slice(const Word& w, size_t i, size_t j) { return Word(w.begin() + (long)i, w.begin() + (long)j); }
Word rev(const Word& w) { return Word(w.rbegin(), w.rend()); }

Expr head(const Expr& z, const Word& w) {
    if (w.empty()) return C()->one();
    Word a{z};
    a.insert(a.end(), w.begin(), w.end());
    return call(C()->function("svmpl", -1), a, C());
}

Expr conj_sym(const Expr& e) { return call(C()->builtin(Builtin::Conjugate), {e}, C()); }

// The conjugate of a letter (rational function of symbols and complex numbers), z <-> zb
Expr bar(const Expr& e, const Expr& z = Expr(), const Expr& zb = Expr()) {
    Context* ctx = C();
    if (is_number(e)) return number(ctx, num_of(e).conj());
    if (z && e == z) return zb;
    if (zb && e == zb) return z;
    switch (e.kind()) {
        case Kind::Symbol: return conj_sym(e);
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            Word t{number(ctx, a.constant.conj())};
            for (size_t i = 0; i < a.terms.size(); ++i) t.push_back(mul(number(ctx, a.coeffs[i].conj()), bar(a.terms[i], z, zb)));
            return add(ctx, t);
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            Word t{number(ctx, m.coeff.conj())};
            for (auto& f : m.factors) t.push_back(bar(f, z, zb));
            return mul(ctx, t);
        }
        case Kind::Pow:
            if (is_integer_number(as<PowNode>(e).exp)) return pow(bar(as<PowNode>(e).base, z, zb), as<PowNode>(e).exp);
            break;
        case Kind::Call:
            if (as<CallNode>(e).head->builtin == Builtin::Conjugate) return as<CallNode>(e).args[0];
            break;
        default: break;
    }
    return conj_sym(e);
}

// log|a|^2
Expr log_abs2(const Expr& a) {
    Context* ctx = C();
    auto number_log = [&](const Num& v) { return hyperlog::log_constant(number(ctx, v * v.conj())); };
    if (is_number(a)) return number_log(num_of(a));
    auto [num, den] = fraction(together(a));
    Word parts;
    for (int side = 0; side < 2; ++side) {
        Expr f = factor(side ? den : num);
        std::vector<Expr> fs{f};
        if (f.kind() == Kind::Mul) {
            fs = as<MulNode>(f).factors;
            fs.push_back(number(ctx, as<MulNode>(f).coeff));
        }
        for (auto& g : fs) {
            Expr base = g;
            long m = side ? -1 : 1;
            if (g.kind() == Kind::Pow && is_integer_number(as<PowNode>(g).exp)) {
                base = as<PowNode>(g).base;
                m *= num_of(as<PowNode>(g).exp).get_si();
            }
            if (!is_number(base)) {  // |base| = |conjugate(base)|
                Expr cb = factor(expand(bar(base)));
                std::string k1 = pr(cb), k0 = pr(base);
                if ((k1.size() < k0.size() || (k1.size() == k0.size() && k1 < k0)) && cb.kind() != Kind::Mul && cb.kind() != Kind::Pow) base = cb;
            }
            parts.push_back(mul(integer(ctx, m), is_number(base) ? number_log(num_of(base)) : head(base, {ctx->zero()})));
        }
    }
    return add(ctx, parts);
}

struct Memo {
    std::map<std::string, Expr> one, y, conj;
    std::map<std::string, Lin> right;
};
Memo& memo() {
    static auto& m = *new Memo;
    return m;
}

// letters in {0, 1, -1} or {0, 1, 2}: off the segment (0, 1), G(w; 1) an alternating sum
bool alternating(const Word& w) {
    bool minus = false, two = false;
    for (auto& l : w) {
        if (!is_integer_number(l)) return false;
        const Num& v = num_of(l);
        if (v.compare(Num(-1)) == 0) minus = true;
        else if (v.compare(Num(2)) == 0) two = true;
        else if (!v.is_zero() && !v.is_one()) return false;
    }
    return !(minus && two);
}

// w as sum c w' with no w' starting with 1 or ending with 0, modulo shuffles with the letters 1 and 0 (which vanish)
Lin regular_words(const Word& w) {
    Context* ctx = C();
    Lin out;
    size_t n = w.size();
    bool tail = !w.empty() && zero(w.back()), lead = !w.empty() && is1(w.front());
    if (!tail && !lead) { ladd(out, w, ctx->one()); return out; }
    size_t k = 0;
    while (k < n && (tail ? zero(w[n - 1 - k]) : is1(w[k]))) ++k;
    if (k == n) return out;
    Word rest = tail ? slice(w, 0, n - 1) : slice(w, 1, n);
    Lin sh;
    shuffle_into(Word{tail ? w.back() : w.front()}, rest, ctx->one(), sh);
    std::string self = key(w);
    for (auto& [kk, e] : sh) {
        if (kk == self) continue;
        Expr c = div(neg(e.c), integer(ctx, (long)k));
        for (auto& [k2, e2] : regular_words(e.w)) ladd(out, e2.w, mul(c, e2.c));
    }
    lclean(out);
    return out;
}

const Lin& right(const Word& b);

// cL(1)[w], regularised (log|z|^2 -> 0 at 0, log|1 - z|^2 -> 0 at 1)
Expr value_one(const Word& w) {
    Context* ctx = C();
    if (w.empty()) return ctx->one();
    auto k = key(w);
    auto it = memo().one.find(k);
    if (it != memo().one.end()) return it->second;
    SVWord b;
    for (auto& l : w) {
        if (zero(l)) b.push_back(0);
        else if (is1(l)) b.push_back(1);
        else break;
    }
    Expr r;
    if (b.size() == w.size()) {
        r = sv_at_one(b, "G");
    } else if (alternating(w)) {  // Euler sums: the expansion at z = 1 is exact
        Word parts;
        for (size_t cut = 0; cut <= w.size(); ++cut) {
            Expr left = hyperlog::regularized_g1(slice(w, 0, cut));
            if (is_zero(left)) continue;
            for (auto& [kk, e] : right(slice(w, cut, w.size())))
                parts.push_back(mul(ctx, {left, e.c, hyperlog::regularized_g1(e.w)}));
        }
        r = zeta_reduce(expand(add(ctx, parts)));
    } else {
        Word parts;
        for (auto& [kk, e] : regular_words(w)) {
            Expr v = head(ctx->one(), e.w);
            if (e.w.size() == 1) v = log_abs2(sub(ctx->one(), pow_si(e.w[0], -1)));
            parts.push_back(mul(e.c, v));
        }
        r = expand(add(ctx, parts));
    }
    return memo().one.emplace(k, r).first->second;
}

// cL(a)[w], regularised with log|z - a|^2 -> 0: cL(a) = exp(-l x_a) cL(1)|_(letters/a) exp(l x_0), l = log|a|^2
Expr value_at(const Word& w, const Expr& a) {
    Context* ctx = C();
    size_t n = w.size();
    if (!n) return ctx->one();
    if (zero(a)) return ctx->zero();
    Expr l = log_abs2(a);
    auto power = [&](const Expr& x, size_t k) {
        if (!k) return ctx->one();
        Num f(1);
        for (size_t i = 2; i <= k; ++i) f *= Num((long)i);
        return mul(number(ctx, Num(1) / f), pow_si(x, (long)k));
    };
    Word scaled;
    for (auto& s : w) scaled.push_back(canon(div(s, a)));
    Word parts;
    for (size_t i = 0; i <= n; ++i) {
        if (i && !is1(scaled[i - 1])) break;
        for (size_t j = n + 1; j-- > i;) {
            if (j < n && !zero(scaled[j])) break;
            Expr c = mul(power(neg(l), i), power(l, n - j));
            if (!is_zero(c)) parts.push_back(mul(c, value_one(slice(scaled, i, j))));
        }
    }
    return expand(add(ctx, parts));
}

// cL(oo)[w], regularised with log|1/z|^2 -> 0 (z itself the variable). In x = z/b, b the first letter != 0,
// cL(oo) = exp(-l sum_a x_a) cL_x(oo) exp(l x_0), l = log|b|^2, and y = x/(x - 1) takes oo to 1:
// w_s -> w_(s/(s-1)) - w_1 (w_1 -> -w_1).
Expr value_inf(const Word& w) {
    Context* ctx = C();
    size_t n = w.size();
    if (!n) return ctx->one();
    Expr b;
    for (auto& s : w)
        if (!b && !zero(s)) b = s;
    if (!b) return ctx->zero();
    Expr l = log_abs2(b);
    auto power = [&](const Expr& x, size_t k) {
        Num f(1);
        for (size_t i = 2; i <= k; ++i) f *= Num((long)i);
        return k ? mul(number(ctx, Num(1) / f), pow_si(x, (long)k)) : ctx->one();
    };
    auto image = [&](const Word& u) {
        Lin acc;
        ladd(acc, {}, ctx->one());
        for (auto& s0 : u) {
            Expr s = canon(div(s0, b));
            bool one = is1(s);
            Expr t = one ? Expr() : canon(div(s, sub(s, ctx->one())));
            Lin next;
            for (auto& [k, e] : acc) {
                if (!one) {
                    Word w1 = e.w;
                    w1.push_back(t);
                    ladd(next, w1, e.c);
                }
                Word w2 = e.w;
                w2.push_back(ctx->one());
                ladd(next, w2, neg(e.c));
            }
            acc = std::move(next);
        }
        Word parts;
        for (auto& [k, e] : acc) parts.push_back(mul(e.c, value_one(e.w)));
        return add(ctx, parts);
    };
    Word parts;
    for (size_t i = 0; i <= n; ++i)
        for (size_t j = n + 1; j-- > i;) {
            if (j < n && !zero(w[j])) break;
            Expr c = mul(power(neg(l), i), power(l, n - j));
            if (!is_zero(c)) parts.push_back(mul(c, image(slice(w, i, j))));
        }
    return simp(add(ctx, parts));
}

// y_a[w] = sum over w = u a v of (-1)^|u| cL(a)[u reversed] cL(a)[v]
Expr y_coeff(const Expr& a, const Word& w) {
    Context* ctx = C();
    if (zero(a)) return w.size() == 1 && zero(w[0]) ? ctx->one() : ctx->zero();
    auto k = pr(a) + "@" + key(w);
    auto it = memo().y.find(k);
    if (it != memo().y.end()) return it->second;
    Word parts;
    for (size_t i = 0; i < w.size(); ++i) {
        if (!zero(sub(w[i], a))) continue;
        Expr left = value_at(rev(slice(w, 0, i)), a);
        if (is_zero(left)) continue;
        Expr t = mul(left, value_at(slice(w, i + 1, w.size()), a));
        parts.push_back(i % 2 ? neg(t) : t);
    }
    Expr r = simp(add(ctx, parts));
    return memo().y.emplace(k, r).first->second;
}

Word distinct(const Word& w) {
    Word d;
    for (auto& l : w) {
        bool seen = false;
        for (auto& m : d) seen = seen || l == m || zero(sub(l, m));
        if (!seen) d.push_back(l);
    }
    return d;
}

// [L~bar_Y(zb)]_b = sum c Gbar(v; zb): the words v with their letters not yet conjugated
const Lin& right(const Word& b) {
    auto k = key(b);
    auto it = memo().right.find(k);
    if (it != memo().right.end()) return it->second;
    check_deadline();
    Lin out;
    if (b.empty()) {
        ladd(out, {}, C()->one());
    } else {
        for (size_t cut = 1; cut <= b.size(); ++cut) {
            Word b1 = slice(b, 0, cut), b2 = slice(b, cut, b.size());
            for (auto& a : distinct(b1)) {
                Expr y = y_coeff(a, b1);
                if (is_zero(y)) continue;
                for (auto& [kk, e] : right(b2)) {
                    Word v = e.w;
                    v.push_back(a);
                    ladd(out, v, mul(y, e.c));
                }
            }
        }
        lclean(out);
    }
    return memo().right.emplace(k, std::move(out)).first->second;
}

void cite_papers() {
    WOLFSYMB_CITE("Brown2004svmpl");
    WOLFSYMB_CITE("DelDuca2016multiRegge");
    WOLFSYMB_CITE("DuhrDulat2019PolyLogTools");
}

bool sv_general(const Expr& e, Expr& z, Word& w, long& sign) {
    if (e.kind() != Kind::Call) return false;
    auto& c = as<CallNode>(e);
    if (c.head->is_derivative() || (c.head->special != Special::SVHPL && c.head->special != Special::SVMPL) || c.args.empty())
        return false;
    z = c.args[0];
    w.assign(c.args.begin() + 1, c.args.end());
    sign = 1;
    if (c.head->special == Special::SVHPL)
        for (auto& l : w)
            if (is1(l)) sign = -sign;
    return true;
}

// ---------------------------------------------------------------- sums R(z, zb) cG(w; z)

struct Sv {
    Expr z, zb;   // zb: a private symbol or the caller's variable
    Expr user_zb;
    Lin f;
};

Expr zb_symbol() { return symbol(C(), "svZbar"); }

Sv parse(const Expr& e0, const Expr& z, const Expr& zb_user) {
    Context* ctx = C();
    if (z.kind() != Kind::Symbol) throw UnsupportedDomainError("svmpl: the variable must be a symbol");
    Sv S;
    S.z = z;
    S.zb = zb_symbol();
    S.user_zb = zb_user ? zb_user : conj_sym(z);
    Expr e = replace(e0, conj_sym(z), S.zb);
    if (zb_user) e = replace(e, zb_user, S.zb);
    e = expand(e);
    std::vector<std::pair<Num, Expr>> terms;
    if (e.kind() == Kind::Add) {
        auto& a = as<AddNode>(e);
        if (!a.constant.is_zero()) terms.push_back({a.constant, ctx->one()});
        for (size_t i = 0; i < a.terms.size(); ++i) terms.push_back({a.coeffs[i], a.terms[i]});
    } else if (!is_zero(e)) {
        terms.push_back({Num(1), e});
    }
    for (auto& [k, t] : terms) {
        Num coeff = k;
        std::vector<Expr> fs{t};
        if (t.kind() == Kind::Mul) {
            fs = as<MulNode>(t).factors;
            coeff = coeff * as<MulNode>(t).coeff;
        }
        Word rat{number(ctx, coeff)};
        Lin acc;
        ladd(acc, {}, ctx->one());
        for (auto& f : fs) {
            Expr base = f;
            long p = 1;
            if (f.kind() == Kind::Pow && is_integer_number(as<PowNode>(f).exp) && num_of(as<PowNode>(f).exp).compare(Num(0)) > 0) {
                base = as<PowNode>(f).base;
                p = num_of(as<PowNode>(f).exp).get_si();
            }
            Expr x;
            Word w;
            long sign;
            if (sv_general(base, x, w, sign) && (depends_on(base, z) || depends_on(base, S.zb))) {
                if (!(x == z)) throw UnsupportedDomainError("svmpl: " + ps(base) + " is not a function of " + ps(z) +
                                                            " itself (use svg_shift, sv_rewrite)");
                for (auto& l : w)
                    if (depends_on(l, z) || depends_on(l, S.zb))
                        throw UnsupportedDomainError("svmpl: letters depending on " + ps(z) + " are not supported");
                for (long i = 0; i < p; ++i) {
                    Lin next;
                    for (auto& [kk, en] : acc) shuffle_into(en.w, w, sign == 1 ? en.c : neg(en.c), next);
                    acc = std::move(next);
                }
                continue;
            }
            if (depends_on(f, z) || depends_on(f, S.zb))
                for (const Expr& n : postorder(f))
                    if (n.kind() == Kind::Call && (depends_on(n, z) || depends_on(n, S.zb)))
                        throw UnsupportedDomainError("svmpl: " + ps(f) + " is neither rational nor svmpl(" + ps(z) +
                                                     ", ...) (svg_map turns mpl, hpl, log into their single-valued versions)");
            rat.push_back(f);
        }
        Expr R = mul(ctx, rat);
        for (auto& [kk, en] : acc) ladd(S.f, en.w, mul(R, en.c));
    }
    lclean(S.f);
    return S;
}

Expr unparse(const Sv& S, const Lin& f) {
    Word parts;
    for (auto& [k, e] : f) parts.push_back(mul(replace(e.c, S.zb, S.user_zb), head(S.z, e.w)));
    return add(C(), parts);
}

Lin dz(const Sv& S, const Lin& f) {
    Lin out;
    for (auto& [k, e] : f) {
        if (depends_on(e.c, S.z)) ladd(out, e.w, diff(e.c, S.z));
        if (!e.w.empty()) ladd(out, slice(e.w, 1, e.w.size()), div(e.c, sub(S.z, e.w[0])));
    }
    lclean(out);
    return out;
}

Lin dzbar(const Sv& S, const Lin& f) {
    Lin out;
    for (auto& [k, e] : f) {
        if (depends_on(e.c, S.zb)) ladd(out, e.w, diff(e.c, S.zb));
        for (size_t cut = 0; cut < e.w.size(); ++cut) {
            Word b = slice(e.w, cut, e.w.size());
            for (auto& a : distinct(b)) {
                Expr y = y_coeff(a, b);
                if (!is_zero(y)) ladd(out, slice(e.w, 0, cut), mul(e.c, div(y, sub(S.zb, bar(a)))));
            }
        }
    }
    lclean(out);
    return out;
}

bool real_letters(const Word& w) {
    for (auto& l : w)
        if (!is_number(l) || !num_of(l).is_real()) return false;
    return true;
}

Expr conj_const(const Expr& c);

// conj cG(w; z) = sum c_v cG(v; z): its holomorphic part is the conjugate of the antiholomorphic part of cG(w; z)
Lin conj_word(const Word& w) {
    Lin out;
    for (auto& [k, e] : right(w)) ladd(out, e.w, conj_const(e.c));
    return out;
}

Expr conj_const(const Expr& c) {
    Context* ctx = C();
    if (is_number(c)) return number(ctx, num_of(c).conj());
    Expr x;
    Word w;
    long sign;
    if (sv_general(c, x, w, sign)) {
        if ((is_number(x) && num_of(x).is_real() && real_letters(w)) || w.size() == 1) return c;
        auto k = pr(c);
        auto it = memo().conj.find(k);
        if (it != memo().conj.end()) return it->second;
        Word parts;
        for (auto& [kk, e] : conj_word(w)) parts.push_back(mul(e.c, value_at(e.w, x)));
        Expr r = expand(add(ctx, parts));
        if (sign < 0) r = neg(r);
        return memo().conj.emplace(k, r).first->second;
    }
    if (c.kind() == Kind::Add) {
        auto& a = as<AddNode>(c);
        Word t{number(ctx, a.constant.conj())};
        for (size_t i = 0; i < a.terms.size(); ++i) t.push_back(mul(number(ctx, a.coeffs[i].conj()), conj_const(a.terms[i])));
        return add(ctx, t);
    }
    if (c.kind() == Kind::Mul) {
        auto& m = as<MulNode>(c);
        Word t{number(ctx, m.coeff.conj())};
        for (auto& f : m.factors) t.push_back(conj_const(f));
        return mul(ctx, t);
    }
    if (c.kind() == Kind::Pow) return pow(conj_const(as<PowNode>(c).base), as<PowNode>(c).exp);
    if (c.kind() == Kind::Symbol) return bar(c);
    if (c.kind() == Kind::Call && as<CallNode>(c).head->builtin == Builtin::Conjugate) return as<CallNode>(c).args[0];
    return c;  // zeta values, logs of positive numbers, pi
}

Lin conjugate(const Sv& S, const Lin& f) {
    Lin out;
    Expr t1 = symbol(C(), "svSwap");
    for (auto& [k, e] : f) {
        // swap z and zb, conjugate the rest of the coefficient
        Expr c = replace(replace(e.c, S.z, t1), S.zb, conj_sym(S.z));
        c = conj_const(c);                       // t1 -> conjugate(t1), conjugate(z) -> z
        c = replace(c, conj_sym(t1), S.zb);
        for (auto& [kk, v] : conj_word(e.w)) ladd(out, v.w, mul(c, v.c));
    }
    lclean(out);
    return out;
}

Lin integrate_z(const Sv& S, const Lin& f) {
    std::vector<std::pair<Expr, Word>> terms;
    for (auto& [k, e] : f) terms.push_back({e.c, e.w});
    Lin out;
    for (auto& [R, w] : hyperlog::primitive_words(terms, S.z)) {
        for (auto& l : w)
            if (depends_on(l, S.zb))
                throw UnsupportedDomainError("svmpl: the integral has a letter depending on the conjugate variable (a pole at " +
                                             ps(S.z) + " = " + ps(replace(l, S.zb, S.user_zb)) + "); not supported");
        ladd(out, w, R);
    }
    lclean(out);
    return out;
}

// ---------------------------------------------------------------- expansions

using Ser2 = std::map<std::pair<int, int>, std::map<int, Expr>>;  // (power of t, of tb) -> power of L -> coefficient

struct Point {
    bool inf = false;
    Expr c;
};

// cG(w; z) = sum cG(u; t) const: words in the local variable t = z - c or 1/z
Lin local_words(const Word& w, const Point& p) {
    Context* ctx = C();
    Lin out;
    for (size_t cut = 0; cut <= w.size(); ++cut) {
        Word u = slice(w, 0, cut), v = slice(w, cut, w.size());
        if (!p.inf) {
            Expr c = value_at(v, p.c);
            if (is_zero(c)) continue;
            Word us;
            for (auto& l : u) us.push_back(canon(sub(l, p.c)));
            ladd(out, us, c);
            continue;
        }
        auto expand_letters = [&](const Word& x, const std::function<Expr(const Expr&)>& image, const Expr& extra) {
            Lin acc;
            ladd(acc, {}, ctx->one());
            for (auto& s : x) {
                Lin next;
                Expr b = image(s);
                for (auto& [k, e] : acc) {
                    if (b) {
                        Word w1 = e.w;
                        w1.push_back(b);
                        ladd(next, w1, e.c);
                    }
                    Word w2 = e.w;
                    w2.push_back(extra);
                    ladd(next, w2, neg(e.c));
                }
                acc = std::move(next);
            }
            return acc;
        };
        Expr c = value_inf(v);
        if (is_zero(c)) continue;
        for (auto& [k, e] : expand_letters(u, [&](const Expr& s) { return zero(s) ? Expr() : canon(pow_si(s, -1)); }, ctx->zero()))
            ladd(out, e.w, mul(e.c, c));
    }
    lclean(out);
    return out;
}

// cG(u; t) at t = 0 through t^M tb^N. The total depends on log t + log tb = L only: log t -> L, log tb -> 0.
Ser2 series_at0(const Word& u, int M, int N) {
    Ser2 out;
    for (size_t cut = 0; cut <= u.size(); ++cut) {
        Word b = slice(u, cut, u.size());
        auto left = hyperlog::word_series(slice(u, 0, cut), M);
        for (auto& [k, e] : right(b)) {
            Word vb;
            for (auto& l : e.w) vb.push_back(bar(l));
            auto rs = hyperlog::word_series(vb, N);
            for (auto& [mj, c1] : left)
                for (auto& [nj, c2] : rs) {
                    if (nj.second) continue;
                    auto& slot = out[{mj.first, nj.first}];
                    Expr c = mul(C(), {c1, c2, e.c});
                    auto it = slot.find(mj.second);
                    if (it == slot.end()) slot.emplace(mj.second, c);
                    else it->second = add(it->second, c);
                }
        }
    }
    return out;
}

// Laurent coefficients of a rational function of x at x = c (t = x - c) or infinity (t = 1/x) through t^n
std::map<int, Expr> laurent(const Expr& R, const Expr& x, const Point& p, int n) {
    Context* ctx = C();
    std::map<int, Expr> out;
    if (!depends_on(R, x)) { out[0] = R; return out; }
    Expr t = symbol(ctx, "svLocal");
    Expr f = cancel(together(replace(R, x, p.inf ? pow_si(t, -1) : add(p.c, t))));
    auto [num, den] = fraction(f);
    std::map<int, Expr> a, b;
    for (auto& [ex, c] : coefficients(expand(num), {t})) a[(int)ex[0]] = c;
    for (auto& [ex, c] : coefficients(expand(den), {t})) b[(int)ex[0]] = c;
    if (a.empty()) return out;
    int vb = b.begin()->first, v = a.begin()->first - vb;
    Expr b0 = b.begin()->second;
    for (int k = v; k <= n; ++k) {
        Word parts;
        auto ia = a.find(k + vb);
        if (ia != a.end()) parts.push_back(ia->second);
        for (auto& [j, c] : b)
            if (j > vb && k - (j - vb) >= v) {
                auto io = out.find(k - (j - vb));
                if (io != out.end()) parts.push_back(neg(mul(c, io->second)));
            }
        Expr r = canon(div(add(ctx, parts), b0));
        if (!is_zero(r)) out[k] = r;
    }
    return out;
}

int pole_order(const Expr& R, const Expr& x, const Point& p) {  // -valuation, at least 0
    if (!depends_on(R, x)) return 0;
    Expr t = symbol(C(), "svLocal");
    auto [num, den] = fraction(cancel(together(replace(R, x, p.inf ? pow_si(t, -1) : add(p.c, t)))));
    auto low = [&](const Expr& q) {
        long m = -1;
        for (auto& [ex, c] : coefficients(expand(q), {t}))
            if (m < 0 || ex[0] < m) m = ex[0];
        return m < 0 ? 0 : m;
    };
    return (int)std::max<long>(0, low(den) - low(num));
}

// The expansion of sum R cG(w) at p: coefficients of t^i tb^j L^p for i <= I, j <= J
Ser2 expand_at(const Sv& S, const Lin& f, const Point& p, int I, int J) {
    Ser2 out;
    Point pb{p.inf, p.inf ? Expr() : bar(p.c)};
    for (auto& [k, e] : f) {
        check_deadline();
        int kz = pole_order(e.c, S.z, p), kb = pole_order(e.c, S.zb, pb);
        std::vector<std::tuple<int, int, Expr>> R;
        for (auto& [i, c] : laurent(e.c, S.z, p, I))
            for (auto& [j, d] : laurent(c, S.zb, pb, J)) R.emplace_back(i, j, d);
        if (R.empty()) continue;
        for (auto& [kk, lw] : local_words(e.w, p))
            for (auto& [mn, ls] : series_at0(lw.w, I + kz, J + kb))
                for (auto& [i, j, d] : R) {
                    int a = i + mn.first, b = j + mn.second;
                    if (a > I || b > J) continue;
                    for (auto& [q, c] : ls) {
                        auto& slot = out[{a, b}];
                        Expr v = mul(C(), {d, lw.c, c});
                        auto it = slot.find(q);
                        if (it == slot.end()) slot.emplace(q, v);
                        else it->second = add(it->second, v);
                    }
                }
    }
    for (auto it = out.begin(); it != out.end();) {
        for (auto q = it->second.begin(); q != it->second.end();) {
            q->second = simp(q->second);
            q = is_zero(q->second) ? it->second.erase(q) : std::next(q);
        }
        it = it->second.empty() ? out.erase(it) : std::next(it);
    }
    return out;
}

// the zeros of the denominator of R in x (linear factors)
void poles(const Expr& R, const Expr& x, Word& out) {
    if (!depends_on(R, x)) return;
    Expr den = factor(fraction(cancel(together(R))).second);
    for (auto& g : den.kind() == Kind::Mul ? as<MulNode>(den).factors : std::vector<Expr>{den}) {
        Expr b = g.kind() == Kind::Pow ? as<PowNode>(g).base : g;
        if (!depends_on(b, x)) continue;
        if (degree(b, x) != 1)
            throw UnsupportedDomainError("svmpl: the denominator factor " + ps(b) + " is not linear in " + ps(x));
        Expr c0 = expand(replace(b, x, C()->zero()));
        out.push_back(canon(neg(div(mul(c0, x), expand(sub(b, c0))))));
    }
}

}  // namespace

// ---------------------------------------------------------------- public

Expr svg_expand(const Expr& e, const Expr& zb) {
    cite_papers();
    std::lock_guard<std::recursive_mutex> lock(mu());
    Context* ctx = C();
    return expand(map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        Expr z;
        Word w;
        long sign;
        if (!sv_general(r, z, w, sign) || w.empty() || is_number(z)) return r;
        Expr zbe = zb ? zb : bar(z);
        auto G = [&](const Expr& x, const Word& u) {
            if (u.empty()) return ctx->one();
            Word a{x};
            a.insert(a.end(), u.begin(), u.end());
            return call(ctx->function("mpl", -1), a, ctx);
        };
        Word parts;
        for (size_t cut = 0; cut <= w.size(); ++cut) {
            Expr left = G(z, slice(w, 0, cut));
            for (auto& [k, t] : right(slice(w, cut, w.size()))) {
                Word vb;
                for (auto& l : t.w) vb.push_back(bar(l));
                parts.push_back(mul(ctx, {t.c, left, G(zbe, vb)}));
            }
        }
        Expr v = add(ctx, parts);
        return sign == 1 ? v : neg(v);
    }));
}

Expr svg_dz(const Expr& e, const Expr& z, const Expr& zb) {
    cite_papers();
    std::lock_guard<std::recursive_mutex> lock(mu());
    Sv S = parse(e, z, zb);
    return unparse(S, dz(S, S.f));
}

Expr svg_dzbar(const Expr& e, const Expr& z, const Expr& zb) {
    cite_papers();
    std::lock_guard<std::recursive_mutex> lock(mu());
    Sv S = parse(e, z, zb);
    return unparse(S, dzbar(S, S.f));
}

Expr svg_conjugate(const Expr& e, const Expr& z, const Expr& zb) {
    cite_papers();
    std::lock_guard<std::recursive_mutex> lock(mu());
    Sv S = parse(e, z, zb);
    return unparse(S, conjugate(S, S.f));
}

Expr svg_shift(const Expr& e, const Expr& z, const Expr& c, bool at_infinity) {
    cite_papers();
    std::lock_guard<std::recursive_mutex> lock(mu());
    Sv S = parse(e, z, Expr());
    Point p{at_infinity, c};
    Expr t = at_infinity ? pow_si(z, -1) : sub(z, c);
    Word parts;
    for (auto& [k, en] : S.f)
        for (auto& [kk, l] : local_words(en.w, p))
            parts.push_back(mul(C(), {replace(en.c, S.zb, S.user_zb), l.c, head(t, l.w)}));
    return add(C(), parts);
}

Expr svg_series(const Expr& e, const Expr& z, const Expr& c, bool at_infinity, const Expr& L, int order, const Expr& zb) {
    cite_papers();
    std::lock_guard<std::recursive_mutex> lock(mu());
    Sv S = parse(e, z, zb);
    Point p{at_infinity, c};
    Expr t = at_infinity ? pow_si(z, -1) : sub(z, c);
    Expr tb = at_infinity ? pow_si(S.user_zb, -1) : sub(S.user_zb, bar(c));
    Word parts;
    for (auto& [ij, ls] : expand_at(S, S.f, p, order, order))
        for (auto& [q, v] : ls) parts.push_back(mul(C(), {v, pow_si(t, ij.first), pow_si(tb, ij.second), pow_si(L, q)}));
    return add(C(), parts);
}

std::vector<SvTerm> svg_series_terms(const Expr& e, const Expr& z, const Expr& c, bool at_infinity, int order, const Expr& zb) {
    std::lock_guard<std::recursive_mutex> lock(mu());
    Sv S = parse(e, z, zb);
    std::vector<SvTerm> out;
    for (auto& [ij, ls] : expand_at(S, S.f, Point{at_infinity, c}, order, order))
        for (auto& [q, v] : ls) out.push_back({ij.first, ij.second, q, v});
    return out;
}

Expr svg_integrate(const Expr& e, const Expr& z, const std::string& wrt, const Expr& zb) {
    cite_papers();
    WOLFSYMB_CITE("Schnetz2014graphical");
    std::lock_guard<std::recursive_mutex> lock(mu());
    Sv S = parse(e, z, zb);
    if (wrt == "z") return unparse(S, integrate_z(S, S.f));
    if (wrt != "zbar") throw UnsupportedDomainError("svg_integrate: the variable is \"z\" or \"zbar\"");
    return unparse(S, conjugate(S, integrate_z(S, conjugate(S, S.f))));
}

Expr svg_plane_integral(const Expr& e, const Expr& z, const Expr& zb) {
    cite_papers();
    WOLFSYMB_CITE("Schnetz2014graphical");
    std::lock_guard<std::recursive_mutex> lock(mu());
    Context* ctx = C();
    Sv S = parse(e, z, zb);
    Word pts{ctx->zero()};
    for (auto& [k, en] : S.f) {
        for (auto& l : en.w) pts.push_back(l);
        poles(en.c, S.z, pts);
        Word pb;
        poles(en.c, S.zb, pb);
        for (auto& b : pb) {
            if (depends_on(b, S.z)) throw UnsupportedDomainError("svmpl: a pole at " + ps(S.zb) + " depending on " + ps(S.z));
            pts.push_back(bar(b));
        }
    }
    for (auto& q : pts)
        if (depends_on(q, S.zb) || depends_on(q, S.z))
            throw UnsupportedDomainError("svmpl: a pole at " + ps(z) + " = " + ps(replace(q, S.zb, S.user_zb)) + " is not supported");
    pts = distinct(pts);
    // convergence: no |t|^(2k), k <= -1 (at infinity in t = 1/z: k <= 1) after the angular integration
    auto check = [&](const Point& p, int top) {
        for (auto& [ij, ls] : expand_at(S, S.f, p, top, top))
            if (ij.first == ij.second)
                throw Divergent("svmpl: the integral over the plane diverges at " + ps(z) + " = " +
                                (p.inf ? std::string("infinity") : ps(p.c)));
    };
    for (auto& q : pts) check(Point{false, q}, -1);
    check(Point{true, Expr()}, 1);
    Lin F = integrate_z(S, S.f);
    auto residue = [&](const Point& p) {  // of 1/tb at finite points, of 1/zb = tb at infinity
        auto s = expand_at(S, F, p, 0, p.inf ? 1 : -1);
        auto it = s.find({0, p.inf ? 1 : -1});
        if (it == s.end()) return ctx->zero();
        auto q = it->second.find(0);
        return q == it->second.end() ? ctx->zero() : q->second;
    };
    Word parts{residue(Point{true, Expr()})};
    for (auto& q : pts) parts.push_back(neg(residue(Point{false, q})));
    return simp(add(ctx, parts));
}

Expr svg_map(const Expr& e) {
    cite_papers();
    std::lock_guard<std::recursive_mutex> lock(mu());
    Context* ctx = C();
    Expr r = map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        if (r.kind() != Kind::Call) return r;
        auto& c = as<CallNode>(r);
        if (c.head->is_derivative()) return r;
        if (c.head->special == Special::MPL || c.head->special == Special::HPL) {
            long sign = 1;
            Word w(c.args.begin() + 1, c.args.end());
            if (c.head->special == Special::HPL)
                for (auto& l : w)
                    if (is1(l)) sign = -sign;
            Expr v = is_number(c.args[0]) ? value_at(w, c.args[0]) : head(c.args[0], w);
            return sign == 1 ? v : neg(v);
        }
        if (c.head->builtin == Builtin::PolyLog && c.args.size() == 2 && is_integer_number(c.args[0]) &&
            num_of(c.args[0]).compare(Num(0)) > 0) {
            Word w((size_t)num_of(c.args[0]).get_si() - 1, ctx->zero());
            w.push_back(ctx->one());
            return neg(is_number(c.args[1]) ? value_at(w, c.args[1]) : head(c.args[1], w));
        }
        if (c.head->builtin == Builtin::Log && c.args.size() == 1) {
            // log of a linear function of one symbol: log(a + b x) -> log|a|^2 + cG(-a/b; x)
            Expr x = c.args[0];
            auto syms = free_symbols(x);
            if (syms.size() == 1 && degree(expand(x), *syms.begin()) == 1) {
                Expr s = *syms.begin(), a = expand(replace(x, s, ctx->zero())), b = expand(div(expand(sub(x, a)), s));
                if (is_zero(a)) return add(log_abs2(b), head(s, {ctx->zero()}));
                return add(log_abs2(a), head(s, {canon(neg(div(a, b)))}));
            }
            return log_abs2(x);
        }
        return r;
    });
    // pi -> 0 and zeta values -> their single-valued versions
    r = replace(r, constant(ctx, ConstantId::Pi), ctx->zero());
    return expand(map_bottom_up(r, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr q = kids.empty() ? n : rebuild(n, kids);
        if (q.kind() == Kind::Call && as<CallNode>(q).head->name == "zeta" && is_number(q.kind() == Kind::Call ? as<CallNode>(q).args[0] : q)) {
            const Num& v = num_of(as<CallNode>(q).args[0]);
            if (as<CallNode>(q).args.size() == 1 && v.is_integer() && v.compare(Num(1)) > 0)
                return v.get_si() % 2 ? mul(integer(ctx, 2), q) : ctx->zero();
        }
        return q;
    }));
}

void svgpl_acb(acb_t out, const std::vector<Expr>& letters, const Expr& zexpr, const acb_t z, slong prec) {
    std::lock_guard<std::recursive_mutex> lock(mu());
    if (!letters.empty() && zero(sub(letters[0], zexpr)))
        throw UnsupportedDomainError("evaluate: svmpl(a, a, ...) diverges");
    // all G(v; z) with the letters of the word; at z = a letter the leading ones are regularised (log(z - a) -> 0): the
    // divergent pieces cancel in the total
    Word alpha = distinct(letters);
    long zl = -1;
    for (size_t i = 0; i < alpha.size(); ++i)
        if (zero(sub(alpha[i], zexpr))) zl = (long)i;
    auto index = [&](const Expr& l) {
        for (size_t i = 0; i < alpha.size(); ++i)
            if (l == alpha[i] || zero(sub(l, alpha[i]))) return (int)i;
        return -1;
    };
    Expr zletter = zl >= 0 ? alpha[(size_t)zl] : Expr();
    std::map<std::string, size_t> idx;
    std::vector<std::vector<int>> words;
    std::map<std::string, Lin> regs;
    std::function<Lin(const Word&)> regular = [&](const Word& w) -> Lin {  // shuffle out leading letters equal to z
        Lin L;
        if (w.empty() || zl < 0 || index(w[0]) != zl) { ladd(L, w, C()->one()); return L; }
        size_t k = 0;
        while (k < w.size() && index(w[k]) == zl) ++k;
        if (k == w.size()) return L;
        Lin sh;
        shuffle_into(Word{w[0]}, slice(w, 1, w.size()), C()->one(), sh);
        std::string self = key(w);
        for (auto& [kk, e] : sh) {
            if (kk == self) continue;
            for (auto& [k2, e2] : regular(e.w)) ladd(L, e2.w, div(neg(mul(e.c, e2.c)), integer(C(), (long)k)));
        }
        return L;
    };
    auto need = [&](const Word& w) {
        auto k = key(w);
        if (regs.count(k)) return;
        Lin L = regular(w);
        for (auto& [kk, e] : L)
            if (!e.w.empty() && !idx.count(kk)) {
                idx.emplace(kk, words.size());
                std::vector<int> iw;
                for (auto& l : e.w) iw.push_back(index(l));
                words.push_back(iw);
            }
        regs.emplace(k, std::move(L));
    };
    struct T { Word u, v; Expr c; };
    std::vector<T> terms;
    for (size_t cut = 0; cut <= letters.size(); ++cut) {
        Word u = slice(letters, 0, cut);
        for (auto& [k, e] : right(slice(letters, cut, letters.size()))) {
            terms.push_back({u, e.w, e.c});
            need(u);
            need(e.w);
        }
    }
    slong nw = (slong)std::max<size_t>(words.size(), 1), nl = (slong)alpha.size();
    acb_ptr vals = _acb_vec_init(nw), lt = _acb_vec_init(std::max<slong>(nl, 1));
    acb_t a, b, c;
    acb_init(a);
    acb_init(b);
    acb_init(c);
    auto done = [&] {
        _acb_vec_clear(vals, nw);
        _acb_vec_clear(lt, std::max<slong>(nl, 1));
        acb_clear(a);
        acb_clear(b);
        acb_clear(c);
    };
    try {
        for (slong i = 0; i < nl; ++i) evaluate_acb_at(alpha[(size_t)i], lt + i, prec);
        if (!words.empty()) polylog::mpl_batch(vals, words, lt, nl, z, (int)zl, prec);
        auto G = [&](acb_t r, const Word& w) {
            acb_zero(r);
            for (auto& [kk, e] : regs.at(key(w))) {
                acb_t t;
                acb_init(t);
                evaluate_acb_at(e.c, t, prec);
                if (!e.w.empty()) acb_mul(t, t, vals + idx.at(kk), prec);
                acb_add(r, r, t, prec);
                acb_clear(t);
            }
        };
        acb_zero(out);
        for (auto& t : terms) {
            evaluate_acb_at(t.c, c, prec);
            G(a, t.u);
            G(b, t.v);
            acb_conj(b, b);
            acb_mul(c, c, a, prec);
            acb_addmul(out, c, b, prec);
        }
    } catch (...) {
        done();
        throw;
    }
    done();
}

}  // namespace wolfsymb
