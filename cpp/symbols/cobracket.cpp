// The Lie coalgebra of symbols (Goncharov, math/0208144; Goncharov-Spradlin-Vergu-Volovich, arXiv:1006.5703;
// conventions and the classical-polylogarithm test as in PolyLogTools, Duhr-Dulat arXiv:1904.07279 §7, eqs.
// (47)-(52)):
//   rho(a) = a, rho(a1..an) = rho(a1..a(n-1)) ⊗ an - rho(a2..an) ⊗ a1, Pi = rho/n  (kills shuffle products),
//   antipode S(a1..an) = (-1)^n (an..a1),
//   delta_{p,q}(a1..an) = Pi(a1..ap) ⊗ Pi(a(p+1)..an) - Pi(a(q+1)..an) ⊗ Pi(a1..aq),  p + q = n, p <= q
// (the (p, q) component of (Pi ⊗ Pi)(1 - tau) Delta_dec). A function of weight n is a combination of classical
// polylogarithms Li_n and products of lower weight only if delta_{p,n-p} of its symbol vanishes for 2 <= p <= n - 2
// (a theorem at weight 4, Goncharov; conjectured beyond, supported through weight 6).
#include <map>

#include "core/cite.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "poly/poly.hpp"
#include "symbols/symbol.hpp"

namespace wolfsymb::symbols {

namespace {

using Word = std::vector<Expr>;
struct WordLess {  // by length, then letter hashes (letters are canonical expressions)
    bool operator()(const Word& a, const Word& b) const {
        if (a.size() != b.size()) return a.size() < b.size();
        for (size_t i = 0; i < a.size(); ++i)
            if (a[i].hash() != b[i].hash()) return a[i].hash() < b[i].hash();
        return false;
    }
};
using Lin = std::map<Word, Expr, WordLess>;

bool is_sb(const Expr& e) {
    return e.kind() == Kind::Call && !as<CallNode>(e).head->is_derivative() && as<CallNode>(e).head->name == "SB";
}

void lin_add(Lin& L, const Word& w, const Expr& c) {
    if (is_zero(c)) return;
    auto it = L.find(w);
    if (it == L.end()) L.emplace(w, c);
    else it->second = add(it->second, c);
}

// sum c SB(...) -> {letters: c}; every term must contain exactly one SB factor
Lin read(const Expr& sym) {
    Lin L;
    Expr e = expand(sym);
    Context* ctx = e.ctx();
    std::vector<std::pair<Num, Expr>> terms;
    if (e.kind() == Kind::Add) {
        auto& a = as<AddNode>(e);
        if (!a.constant.is_zero()) throw UnsupportedDomainError("symbol: a constant term is not a symbol");
        for (size_t i = 0; i < a.terms.size(); ++i) terms.push_back({a.coeffs[i], a.terms[i]});
    } else if (!is_zero(e)) {
        terms.push_back({Num(1), e});
    }
    for (auto& [k, t] : terms) {
        Num c = k;
        std::vector<Expr> fs = t.kind() == Kind::Mul ? as<MulNode>(t).factors : std::vector<Expr>{t};
        if (t.kind() == Kind::Mul) c = c * as<MulNode>(t).coeff;
        Word w;
        int n = 0;
        std::vector<Expr> rest;
        for (auto& f : fs) {
            if (is_sb(f)) { w = as<CallNode>(f).args; ++n; }
            else rest.push_back(f);
        }
        if (n != 1) throw UnsupportedDomainError("symbol: every term needs exactly one SB(...) factor");
        lin_add(L, w, mul(number(ctx, c), mul(ctx, rest)));
    }
    for (auto it = L.begin(); it != L.end();) {
        it->second = expand(it->second);
        it = is_zero(it->second) ? L.erase(it) : std::next(it);
    }
    return L;
}

Expr write(const Lin& L) {
    Context* ctx = Context::default_context();
    std::vector<Expr> parts;
    for (auto& [w, c] : L) parts.push_back(mul(c, sb(ctx, w)));
    return add(ctx, parts);
}

Lin rho(const Word& w) {
    Context* ctx = Context::default_context();
    Lin out;
    if (w.size() <= 1) { out[w] = ctx->one(); return out; }
    Word head(w.begin(), w.end() - 1), tail(w.begin() + 1, w.end());
    for (auto& [u, c] : rho(head)) {
        Word v = u;
        v.push_back(w.back());
        lin_add(out, v, c);
    }
    for (auto& [u, c] : rho(tail)) {
        Word v = u;
        v.push_back(w.front());
        lin_add(out, v, neg(c));
    }
    for (auto it = out.begin(); it != out.end();) it = is_zero(expand(it->second)) ? out.erase(it) : std::next(it);
    return out;
}

Lin proj(const Word& w) {
    Context* ctx = Context::default_context();
    Lin out;
    Expr inv = number(ctx, Num(1) / Num((long)std::max<size_t>(w.size(), 1)));
    for (auto& [u, c] : rho(w)) lin_add(out, u, mul(inv, c));
    return out;
}

}  // namespace

Expr symbol_product_projector(const Expr& sym) {
    WOLFSYMB_CITE("GSVV2010");
    WOLFSYMB_CITE("DuhrDulat2019PolyLogTools");
    Lin out;
    for (auto& [w, c] : read(sym))
        for (auto& [u, d] : proj(w)) lin_add(out, u, mul(c, d));
    for (auto it = out.begin(); it != out.end();) {
        it->second = expand(it->second);
        it = is_zero(it->second) ? out.erase(it) : std::next(it);
    }
    return write(out);
}

Expr symbol_antipode(const Expr& sym) {
    WOLFSYMB_CITE("DuhrDulat2019PolyLogTools");
    Lin out;
    for (auto& [w, c] : read(sym)) lin_add(out, Word(w.rbegin(), w.rend()), w.size() % 2 ? neg(c) : c);
    return write(out);
}

Expr symbol_cobracket(const Expr& sym, int p) {
    WOLFSYMB_CITE("Goncharov2005");
    WOLFSYMB_CITE("GSVV2010");
    WOLFSYMB_CITE("DuhrDulat2019PolyLogTools");
    Context* ctx = Context::default_context();
    Lin L = read(sym);
    std::map<std::pair<Word, Word>, Expr, std::function<bool(const std::pair<Word, Word>&, const std::pair<Word, Word>&)>> acc(
        [](const std::pair<Word, Word>& a, const std::pair<Word, Word>& b) {
            WordLess l;
            if (l(a.first, b.first)) return true;
            if (l(b.first, a.first)) return false;
            return l(a.second, b.second);
        });
    auto put = [&](const Word& a, const Word& b, const Expr& c) {
        if (is_zero(c)) return;
        auto key = std::make_pair(a, b);
        auto it = acc.find(key);
        if (it == acc.end()) acc.emplace(key, c);
        else it->second = add(it->second, c);
    };
    for (auto& [w, c] : L) {
        int n = (int)w.size(), q = n - p;
        if (p < 1 || q < 1) throw UnsupportedDomainError("symbol_cobracket: need 1 <= p < weight");
        if (p > q) throw UnsupportedDomainError("symbol_cobracket: give p <= weight - p (the component (p, q))");
        Word a1(w.begin(), w.begin() + p), a2(w.begin() + p, w.end());
        for (auto& [u, cu] : proj(a1))
            for (auto& [v, cv] : proj(a2)) put(u, v, mul(ctx, {c, cu, cv}));
        Word b1(w.begin(), w.begin() + q), b2(w.begin() + q, w.end());
        for (auto& [u, cu] : proj(b2))
            for (auto& [v, cv] : proj(b1)) put(u, v, neg(mul(ctx, {c, cu, cv})));
    }
    std::vector<Expr> parts;
    const Head* ct = ctx->function("CT", 2);
    for (auto& [k, c] : acc) {
        Expr cc = expand(c);
        if (!is_zero(cc)) parts.push_back(mul(cc, call(ct, {sb(ctx, k.first), sb(ctx, k.second)}, ctx)));
    }
    return add(ctx, parts);
}

std::vector<int> nonclassical_components(const Expr& sym) {
    Lin L = read(sym);
    if (L.empty()) return {};
    size_t n = L.begin()->first.size();
    for (auto& [w, c] : L)
        if (w.size() != n) throw UnsupportedDomainError("is_classical: the symbol must have a single weight");
    std::vector<int> bad;
    for (int p = 2; p <= (int)n / 2; ++p)
        if (!is_zero(symbol_cobracket(sym, p))) bad.push_back(p);
    return bad;
}

namespace {

// sum c CT(a, b) -> [(c, a, b)]
std::vector<std::tuple<Expr, Expr, Expr>> ct_terms(const Expr& e) {
    std::vector<std::tuple<Expr, Expr, Expr>> out;
    Expr x = expand(e);
    Context* ctx = x.ctx();
    std::vector<std::pair<Num, Expr>> terms;
    if (x.kind() == Kind::Add) {
        auto& a = as<AddNode>(x);
        if (!a.constant.is_zero()) throw UnsupportedDomainError("coproduct: unexpected constant term");
        for (size_t i = 0; i < a.terms.size(); ++i) terms.push_back({a.coeffs[i], a.terms[i]});
    } else if (!is_zero(x)) {
        terms.push_back({Num(1), x});
    }
    for (auto& [k, t] : terms) {
        std::vector<Expr> fs = t.kind() == Kind::Mul ? as<MulNode>(t).factors : std::vector<Expr>{t};
        Num c = t.kind() == Kind::Mul ? k * as<MulNode>(t).coeff : k;
        Expr ct;
        std::vector<Expr> rest{number(ctx, c)};
        for (auto& f : fs) {
            if (f.kind() == Kind::Call && as<CallNode>(f).head->name == "CT" && as<CallNode>(f).args.size() == 2) ct = f;
            else rest.push_back(f);
        }
        if (!ct) throw UnsupportedDomainError("coproduct: a term without CT(...)");
        out.emplace_back(mul(ctx, rest), as<CallNode>(ct).args[0], as<CallNode>(ct).args[1]);
    }
    return out;
}

}  // namespace

Expr coproduct_component(const Expr& F, const std::vector<int>& parts) {
    WOLFSYMB_CITE("Goncharov2005");
    WOLFSYMB_CITE("Duhr2012Hopf");
    WOLFSYMB_CITE("DuhrDulat2019PolyLogTools");
    Context* ctx = F.ctx();
    if (parts.empty()) throw UnsupportedDomainError("coproduct_component: give the weights n1, ..., nk");
    for (int p : parts)
        if (p < 1) throw UnsupportedDomainError("coproduct_component: the weights are positive");
    if (parts.size() == 1) return F;
    std::vector<int> head(parts.begin(), parts.end() - 1);
    std::vector<Expr> out;
    for (auto& [c, f1, f2] : ct_terms(coaction(F, parts.back()))) {
        if (head.size() == 1) {
            out.push_back(mul(c, call(ctx->function("CT", 2), {f1, f2}, ctx)));
            continue;
        }
        Expr inner = coproduct_component(f1, head);
        // CT(a, ..., ) of the inner component, extended by f2
        Expr x = expand(inner);
        std::vector<Expr> terms;
        if (x.kind() == Kind::Add) {
            auto& a = as<AddNode>(x);
            for (size_t i = 0; i < a.terms.size(); ++i) terms.push_back(mul(number(ctx, a.coeffs[i]), a.terms[i]));
        } else if (!is_zero(x)) {
            terms.push_back(x);
        }
        for (auto& t : terms) {
            std::vector<Expr> fs = t.kind() == Kind::Mul ? as<MulNode>(t).factors : std::vector<Expr>{t};
            std::vector<Expr> rest{t.kind() == Kind::Mul ? number(ctx, as<MulNode>(t).coeff) : ctx->one(), c};
            std::vector<Expr> args;
            for (auto& f : fs) {
                if (f.kind() == Kind::Call && as<CallNode>(f).head->name == "CT" && args.empty()) {  // any arity
                    args = as<CallNode>(f).args;
                } else {
                    rest.push_back(f);
                }
            }
            args.push_back(f2);
            out.push_back(mul(mul(ctx, rest), call(ctx->function("CT", (int)args.size()), args, ctx)));
        }
    }
    return expand(add(ctx, out));
}

}  // namespace wolfsymb::symbols
