#include "polylog/svgpl.hpp"

#include <functional>
#include <map>
#include <mutex>
#include <set>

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
    std::map<std::string, Lin> right, fib;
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

// cL(a)[w], regularised with log|z - a|^2 -> 0: cL(a) = exp(-l x_a) cL(1)|_(letters/a) exp(l x_0), l = log|a|^2; one(w) = cL(1)[w]
Expr regular_value(const Word& w, const Expr& a, const Expr& l, const std::function<Expr(const Word&)>& one) {
    Context* ctx = C();
    size_t n = w.size();
    if (!n) return ctx->one();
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
            if (!is_zero(c)) parts.push_back(mul(c, one(slice(scaled, i, j))));
        }
    }
    return expand(add(ctx, parts));
}

Expr value_at(const Word& w, const Expr& a) {
    if (w.empty()) return C()->one();
    if (zero(a)) return C()->zero();
    return regular_value(w, a, log_abs2(a), value_one);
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

// ---------------------------------------------------------------- functions of z in the letters or the argument
//
// cG(a_1..a_n; x), a_i and x rational in z (no conjugate(z)), as sum c_w cG(w; z) with letters and c_w free of z. With
// a_0 = x, a_(n+1) = 0 the total differential of G carries over to d/dz of cG:
//   d/dz cG(a; x) = sum_i cG(.. a_i omitted ..; x) d/dz log[(a_(i-1) - a_i)/(a_(i+1) - a_i)]   (log 0 := 0),
// which is integrated with cG(p, w; z). The constant is the regularised limit z -> 0 (log|z|^2 -> 0): the path from 0 to
// x is cut at the scales z^k of the letters that approach 0 or x, every piece being a value at 1 or infinity.

// r = c z^k (1 + O(z))
struct Lead {
    bool zero = false;
    long k = 0;
    Expr c;
};

Lead leading(const Expr& r, const Expr& z) {
    if (zero(r)) return {true, 0, C()->zero()};
    if (!depends_on(r, z)) return {false, 0, r};
    auto [num, den] = fraction(cancel(together(r)));
    auto low = [&](const Expr& q) {
        std::pair<long, Expr> m{-1, Expr()};
        for (auto& [ex, c] : coefficients(expand(q), {z}))
            if (m.first < 0 || ex[0] < m.first) m = {(long)ex[0], c};
        return m;
    };
    auto n = low(num), d = low(den);
    return {false, n.first - d.first, canon(div(n.second, d.second))};
}

// Reg_(z -> 0) of cL(1)[w], the letters rational in z
Expr limit_one(const Word& w, const Expr& z) {
    Context* ctx = C();
    size_t n = w.size();
    if (!n) return ctx->one();
    bool dep = false;
    for (auto& l : w) dep = dep || depends_on(l, z);
    if (!dep) return value_one(w);
    std::vector<Lead> at0, at1;  // of l and, when l -> 1, of l - 1
    std::set<long> lower, upper;
    for (auto& l : w) {
        Lead a = leading(l, z), b;
        b.k = -1;
        if (!a.zero && a.k > 0) lower.insert(a.k);
        if (!a.zero && a.k == 0 && is1(a.c)) {
            b = leading(sub(l, ctx->one()), z);
            if (!b.zero) upper.insert(b.k);
        }
        at0.push_back(a);
        at1.push_back(b);
    }
    Word P(n + 1, ctx->zero());  // P[j]: the letters 0..j-1, from the end 1 of the path inwards
    P[0] = ctx->one();
    // letter(i): the letter in the variable of the piece, null when it is far away (its form vanishes there)
    auto piece = [&](const std::function<Expr(size_t)>& letter, const std::function<Expr(const Word&)>& value) {
        Word Q = P;
        for (size_t i = 0; i < n; ++i) {
            if (is_zero(P[i])) continue;
            Word u;
            for (size_t j = i; j < n; ++j) {
                Expr l = letter(j);
                if (!l) break;
                u.push_back(l);
                Expr v = value(u);
                if (!is_zero(v)) Q[j + 1] = add(Q[j + 1], mul(P[i], v));
            }
        }
        P = std::move(Q);
    };
    for (auto t = upper.rbegin(); t != upper.rend(); ++t)
        piece([&](size_t j) -> Expr {
                  if (at1[j].zero || at1[j].k > *t) return ctx->zero();
                  return at1[j].k == *t ? at1[j].c : Expr();
              },
              [&](const Word& u) {  // from infinity to 0: the reversed path
                  Expr v = value_inf(rev(u));
                  return u.size() % 2 ? neg(v) : v;
              });
    piece([&](size_t j) -> Expr {
              if (at0[j].zero || at0[j].k > 0) return ctx->zero();
              return at0[j].k == 0 ? at0[j].c : Expr();
          },
          [&](const Word& u) { return value_one(u); });
    for (long k : lower)
        piece([&](size_t j) -> Expr {
                  if (at0[j].zero || at0[j].k > k) return ctx->zero();
                  return at0[j].k == k ? at0[j].c : Expr();
              },
              [&](const Word& u) { return value_inf(u); });
    return P[n];
}

// d log(r)/dz = sum m/(z - p)
std::vector<std::pair<Expr, long>> dlog_letters(const Expr& r, const Expr& z) {
    std::vector<std::pair<Expr, long>> out;
    if (zero(r) || !depends_on(r, z)) return out;
    auto [num, den] = fraction(cancel(together(r)));
    for (int side = 0; side < 2; ++side) {
        Expr f = factor(side ? den : num);
        for (auto& g : f.kind() == Kind::Mul ? as<MulNode>(f).factors : std::vector<Expr>{f}) {
            Expr b = g;
            long m = side ? -1 : 1;
            if (g.kind() == Kind::Pow) {
                b = as<PowNode>(g).base;
                m *= num_of(as<PowNode>(g).exp).get_si();
            }
            if (!depends_on(b, z)) continue;
            if (degree(b, z) != 1)
                throw UnsupportedDomainError("svg_fibration: the letter " + ps(b) + " = 0 is not linear in " + ps(z));
            Expr c0 = expand(replace(b, z, C()->zero()));
            out.push_back({canon(neg(div(mul(c0, z), expand(sub(b, c0))))), m});
        }
    }
    return out;
}

const Lin& fibration_word(const Word& w, const Expr& x, const Expr& z) {
    auto k = pr(z) + "@" + pr(x) + "@" + key(w);
    auto it = memo().fib.find(k);
    if (it != memo().fib.end()) return it->second;
    check_deadline();
    Context* ctx = C();
    Lin out;
    size_t n = w.size();
    bool dep = depends_on(x, z);
    for (auto& l : w) dep = dep || depends_on(l, z);
    if (!n) {
        ladd(out, {}, ctx->one());
    } else if (!dep) {
        ladd(out, {}, value_at(w, x));
    } else if (!zero(x)) {
        ladd(out, {}, regular_value(w, x, log_abs2(leading(x, z).c), [&](const Word& u) { return limit_one(u, z); }));
        for (size_t i = 0; i < n; ++i) {
            std::vector<std::pair<Expr, long>> d = dlog_letters(canon(sub(i ? w[i - 1] : x, w[i])), z);
            for (auto& [p, m] : dlog_letters(canon(sub(i + 1 < n ? w[i + 1] : ctx->zero(), w[i])), z)) {
                bool found = false;
                for (auto& q : d)
                    if (!found && zero(sub(q.first, p))) { q.second -= m; found = true; }
                if (!found) d.push_back({p, -m});
            }
            bool any = false;
            for (auto& q : d) any = any || q.second;
            if (!any) continue;
            Word rest = slice(w, 0, i);
            rest.insert(rest.end(), w.begin() + (long)i + 1, w.end());
            for (auto& [kk, e] : fibration_word(rest, x, z))
                for (auto& [p, m] : d) {
                    if (!m) continue;
                    Word v{p};
                    v.insert(v.end(), e.w.begin(), e.w.end());
                    ladd(out, v, mul(integer(ctx, m), e.c));
                }
        }
        lclean(out);
    }
    return memo().fib.emplace(k, std::move(out)).first->second;
}

// every svmpl call of e that is not svmpl(z, constant letters) in the basis svmpl(z, constant letters)
Expr to_fibration(const Expr& e0, const Expr& z, const Expr& zb_user) {
    Context* ctx = C();
    if (z.kind() != Kind::Symbol) throw UnsupportedDomainError("svg_fibration: the variable must be a symbol");
    Expr b = zb_symbol(), e = replace(e0, conj_sym(z), b);
    if (zb_user) e = replace(e, zb_user, b);
    e = map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        Expr x;
        Word w;
        long sign;
        if (!sv_general(r, x, w, sign) || w.empty()) return r;
        bool hol = depends_on(r, z), anti = depends_on(r, b);
        if (!hol && !anti) return r;
        if (hol && anti)
            throw UnsupportedDomainError("svg_fibration: " + ps(replace(r, b, conj_sym(z))) + " depends on " + ps(z) +
                                         " and on its conjugate");
        if (zero(sub(x, w[0]))) throw Divergent("svg_fibration: svmpl(a, a, ...) diverges");
        if (hol && x == z) {
            bool plain = true;
            for (auto& l : w) plain = plain && !depends_on(l, z);
            if (plain) return r;
        }
        Word parts;
        if (hol) {
            for (auto& [k, en] : fibration_word(w, x, z)) parts.push_back(mul(en.c, head(z, en.w)));
        } else {  // the conjugate of a function of z
            auto flip = [&](const Expr& l) { return canon(bar(replace(l, b, conj_sym(z)))); };
            Word wb;
            for (auto& l : w) wb.push_back(flip(l));
            Lin f = fibration_word(wb, flip(x), z);
            for (auto& [k, en] : f) {
                Expr c = conj_const(en.c);
                for (auto& [kk, v] : conj_word(en.w)) parts.push_back(mul(ctx, {c, v.c, head(z, v.w)}));
            }
        }
        Expr v = add(ctx, parts);
        return sign == 1 ? v : neg(v);
    });
    Sv S = parse(replace(e, b, conj_sym(z)), z, Expr());
    if (zb_user) S.user_zb = zb_user;
    return unparse(S, S.f);
}

// G(w; x) with leading letters equal to x shuffled out (log(x - x) -> 0)
Lin strip_leading(const Word& w, const Expr& x) {
    Lin L;
    size_t k = 0;
    while (k < w.size() && zero(sub(w[k], x))) ++k;
    if (!k) { ladd(L, w, C()->one()); return L; }
    if (k == w.size()) return L;
    Lin sh;
    shuffle_into(Word{w[0]}, slice(w, 1, w.size()), C()->one(), sh);
    std::string self = key(w);
    for (auto& [kk, e] : sh) {
        if (kk == self) continue;
        for (auto& [k2, e2] : strip_leading(e.w, x)) ladd(L, e2.w, div(neg(mul(e.c, e2.c)), integer(C(), (long)k)));
    }
    return L;
}

}  // namespace

// ---------------------------------------------------------------- public

Expr svg_expand(const Expr& e, const Expr& zb) {
    cite_papers();
    std::lock_guard<std::recursive_mutex> lock(mu());
    Context* ctx = C();
    // svmpl(number, letters that are not numbers): a function of the letters. The products are regularised at the
    // argument (leading letters equal to it shuffled out), the constants expanded too.
    auto at_number = [&](const Expr& x, const Word& w) {
        auto G = [&](const Expr& y, const Word& u) {
            Word parts;
            for (auto& [k, t] : strip_leading(u, y)) {
                Word a{y};
                a.insert(a.end(), t.w.begin(), t.w.end());
                parts.push_back(t.w.empty() ? t.c : mul(t.c, call(ctx->function("mpl", -1), a, ctx)));
            }
            return add(ctx, parts);
        };
        Word parts, syms;
        for (size_t cut = 0; cut <= w.size(); ++cut) {
            Expr left = G(x, slice(w, 0, cut));
            if (is_zero(left)) continue;
            for (auto& [k, t] : right(slice(w, cut, w.size()))) {
                Word vb;
                for (auto& l : t.w) vb.push_back(bar(l));
                parts.push_back(mul(ctx, {svg_expand(t.c), left, G(bar(x), vb)}));
            }
        }
        Expr v = add(ctx, parts);
        if (zb)  // the conjugate of the only symbol of the letters
            for (auto& l : w)
                for (auto& t : free_symbols(l)) {
                    bool seen = false;
                    for (auto& q : syms) seen = seen || q == t;
                    if (!seen) syms.push_back(t);
                }
        return syms.size() == 1 ? replace(v, conj_sym(syms[0]), zb) : v;
    };
    return expand(map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        Expr z;
        Word w;
        long sign;
        if (!sv_general(r, z, w, sign) || w.empty()) return r;
        if (is_number(z)) {
            bool constant = true;
            for (auto& l : w) constant = constant && is_number(l);
            if (constant || zero(sub(w[0], z))) return r;
            Expr v = at_number(z, w);
            return sign == 1 ? v : neg(v);
        }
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
    // at a symbolic point the coefficients are functions of it: in the basis svmpl(c, constant letters) when possible
    auto tidy = [&](const Expr& v) {
        if (at_infinity || c.kind() != Kind::Symbol || !depends_on(v, c)) return v;
        try {
            return to_fibration(v, c, Expr());
        } catch (const UnsupportedDomainError&) {
            return v;
        }
    };
    for (auto& [ij, ls] : expand_at(S, S.f, p, order, order))
        for (auto& [q, v0] : ls) {
            Expr v = tidy(v0);
            parts.push_back(mul(C(), {v, pow_si(t, ij.first), pow_si(tb, ij.second), pow_si(L, q)}));
        }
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

namespace {

// The coefficients of log(eps)^q of int d^2z/pi e over |z - a| > eps (a: 0, the singular points), |z| < 1/eps, up to
// terms that vanish for eps -> 0. Without cutoff a divergence is an error.
std::vector<Expr> plane_integral(const Expr& e, const Expr& z, const Expr& zb, bool cutoff) {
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
    // convergence: no |t|^(2k), k <= -1 (at infinity in t = 1/z: k <= 1) after the angular integration; the largest k
    // gives powers of log(eps), the others powers of 1/eps
    auto check = [&](const Point& p, int top) {
        for (auto& [ij, ls] : expand_at(S, S.f, p, top, top))
            if (ij.first == ij.second && !(cutoff && ij.first == top))
                throw Divergent("svmpl: the integral over the plane diverges " + std::string(cutoff ? "like a power " : "") +
                                "at " + ps(z) + " = " + (p.inf ? std::string("infinity") : ps(p.c)));
    };
    for (auto& q : pts) check(Point{false, q}, -1);
    check(Point{true, Expr()}, 1);
    Lin F = integrate_z(S, S.f);
    std::vector<Expr> total;
    auto residue = [&](const Point& p, long sign) {  // of 1/tb at finite points, of 1/zb = tb at infinity; L = 2 log(eps)
        auto s = expand_at(S, F, p, 0, p.inf ? 1 : -1);
        auto it = s.find({0, p.inf ? 1 : -1});
        if (it == s.end()) return;
        for (auto& [q, c] : it->second) {
            if (q && !cutoff) continue;
            while ((int)total.size() <= q) total.push_back(ctx->zero());
            total[(size_t)q] = add(total[(size_t)q], mul(integer(ctx, sign * (1L << q)), c));
        }
    };
    residue(Point{true, Expr()}, 1);
    for (auto& q : pts) residue(Point{false, q}, -1);
    if (total.empty()) total.push_back(ctx->zero());
    for (auto& c : total) c = simp(c);
    while (total.size() > 1 && is_zero(total.back())) total.pop_back();
    return total;
}

}  // namespace

Expr svg_plane_integral(const Expr& e, const Expr& z, const Expr& zb) {
    cite_papers();
    WOLFSYMB_CITE("Schnetz2014graphical");
    std::lock_guard<std::recursive_mutex> lock(mu());
    return plane_integral(e, z, zb, false)[0];
}

std::vector<Expr> svg_plane_integral_cutoff(const Expr& e, const Expr& z, const Expr& zb) {
    cite_papers();
    WOLFSYMB_CITE("Schnetz2014graphical");
    WOLFSYMB_CITE("VanhoveZerbini2018closed");
    std::lock_guard<std::recursive_mutex> lock(mu());
    return plane_integral(e, z, zb, true);
}

Expr svg_fibration(const Expr& e, const Expr& z, const Expr& zb) {
    cite_papers();
    WOLFSYMB_CITE("Panzer2015HyperInt");
    std::lock_guard<std::recursive_mutex> lock(mu());
    return to_fibration(e, z, zb);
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
