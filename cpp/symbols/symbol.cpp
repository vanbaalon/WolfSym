#include "symbols/symbol.hpp"

#include <algorithm>
#include <functional>
#include <map>
#include <set>

#include <flint/fmpz_factor.h>
#include <flint/nmod_mat.h>
#include <flint/ulong_extras.h>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"

namespace wolfsymb {
namespace symbols {

namespace {

using Word = std::vector<int>;
using Sym = std::map<Word, Expr>;  // word -> coefficient (an expression free of transcendental functions)

struct Table {
    Context* ctx;
    bool keep_constants = false;
    ExprMap<int> id;
    std::vector<Expr> letters;
    ExprMap<std::vector<std::pair<int, long>>> entry_memo;
    int letter(const Expr& e) {
        auto it = id.find(e);
        if (it != id.end()) return it->second;
        int k = (int)letters.size();
        letters.push_back(e);
        id.emplace(e, k);
        return k;
    }
};

std::set<Expr, std::function<bool(const Expr&, const Expr&)>> free_symbols_set() {
    return std::set<Expr, std::function<bool(const Expr&, const Expr&)>>(
        [](const Expr& a, const Expr& b) { return compare(a, b) < 0; });
}

std::vector<Expr> letter_symbols(const Expr& e) {
    auto s = free_symbols_set();
    for (const Expr& n : postorder(e))
        if (n.kind() == Kind::Symbol) s.insert(n);
    return std::vector<Expr>(s.begin(), s.end());
}

// A polynomial letter with the sign normalised: positive constant term when it has one, else as factor() gives it.
Expr normalise_letter(const Expr& f) {
    ExprMap<Expr> at0;
    for (const Expr& v : letter_symbols(f)) at0.emplace(v, f.ctx()->zero());
    Expr c0 = at0.empty() ? f : substitute(f, at0);
    if (c0.kind() == Kind::Number && num_of(c0).is_real() && num_of(c0).is_negative_real()) return expand(neg(f));
    return f;
}

// An entry (a rational function) as letters with exponents; constants are dropped or factored into primes.
const std::vector<std::pair<int, long>>& entry_letters(Table& T, const Expr& E) {
    auto it = T.entry_memo.find(E);
    if (it != T.entry_memo.end()) return it->second;
    std::map<int, long> acc;
    if (is_zero(E)) throw UnsupportedDomainError("symbol: an entry is zero (log of 0)");
    Expr f = factor(together(E));
    auto add_number = [&](const Num& c, long sign) {
        if (!T.keep_constants || !c.is_real()) return;
        for (int part = 0; part < 2; ++part) {
            fmpz_t z;
            fmpz_init(z);
            fmpz_abs(z, part ? fmpq_denref(c.re()) : fmpq_numref(c.re()));
            if (!fmpz_is_one(z) && !fmpz_is_zero(z)) {
                fmpz_factor_t fac;
                fmpz_factor_init(fac);
                fmpz_factor(fac, z);
                for (slong i = 0; i < fac->num; ++i) {
                    Num prime(&fac->p[i]);
                    acc[T.letter(number(T.ctx, prime))] += sign * (part ? -1 : 1) * (long)fac->exp[i];
                }
                fmpz_factor_clear(fac);
            }
            fmpz_clear(z);
        }
    };
    std::function<void(const Expr&, long)> walk = [&](const Expr& x, long k) {
        switch (x.kind()) {
            case Kind::Number:
                add_number(num_of(x), k);
                return;
            case Kind::Mul:
                add_number(as<MulNode>(x).coeff, k);
                for (auto& g : as<MulNode>(x).factors) walk(g, k);
                return;
            case Kind::Pow: {
                auto& p = as<PowNode>(x);
                if (is_integer_number(p.exp) && num_of(p.exp).fits_si()) { walk(p.base, k * num_of(p.exp).get_si()); return; }
                break;
            }
            default:
                break;
        }
        if (x.kind() == Kind::Constant) return;  // e.g. pi: a constant entry is dropped
        acc[T.letter(normalise_letter(x))] += k;
    };
    walk(f, 1);
    std::vector<std::pair<int, long>> out;
    for (auto& [l, k] : acc)
        if (k) out.push_back({l, k});
    return T.entry_memo.emplace(E, std::move(out)).first->second;
}

void sym_add(Sym& acc, const Word& w, const Expr& c) {
    auto it = acc.find(w);
    if (it == acc.end()) acc.emplace(w, c);
    else it->second = add(it->second, c);
}

Sym sym_clean(Sym s) {
    for (auto it = s.begin(); it != s.end();) {
        it->second = together(it->second);
        it = is_zero(it->second) ? s.erase(it) : std::next(it);
    }
    return s;
}

void shuffle_words(const Word& a, const Word& b, size_t i, size_t j, Word& cur, std::map<Word, long>& out) {
    if (i == a.size() && j == b.size()) { out[cur] += 1; return; }
    if (i < a.size()) { cur.push_back(a[i]); shuffle_words(a, b, i + 1, j, cur, out); cur.pop_back(); }
    if (j < b.size()) { cur.push_back(b[j]); shuffle_words(a, b, i, j + 1, cur, out); cur.pop_back(); }
}

Sym sym_shuffle(Context* ctx, const Sym& a, const Sym& b) {
    Sym out;
    for (auto& [wa, ca] : a)
        for (auto& [wb, cb] : b) {
            std::map<Word, long> sh;
            Word cur;
            shuffle_words(wa, wb, 0, 0, cur, sh);
            Expr c = mul(ca, cb);
            for (auto& [w, n] : sh) sym_add(out, w, mul(integer(ctx, n), c));
        }
    return out;
}

// S ⊗ entry
Sym sym_append(Context* ctx, const Sym& s, const std::vector<std::pair<int, long>>& entry, long sign = 1) {
    Sym out;
    for (auto& [w, c] : s)
        for (auto& [l, k] : entry) {
            Word w2 = w;
            w2.push_back(l);
            sym_add(out, w2, mul(integer(ctx, sign * k), c));
        }
    return out;
}

bool transcendental(const Expr& e) {
    for (const Expr& n : postorder(e)) {
        if (n.kind() == Kind::Constant) return true;
        if (n.kind() == Kind::Call) {
            auto& c = as<CallNode>(n);
            if (c.head->builtin == Builtin::Log || c.head->builtin == Builtin::PolyLog || c.head->builtin == Builtin::Zeta ||
                c.head->special == Special::MZV || c.head->special == Special::MPL || c.head->special == Special::HPL)
                return true;
        }
    }
    return false;
}

std::string key_of(const std::vector<Expr>& a) {
    std::string k;
    for (auto& x : a) k += print_text(x, "surface") + "|";
    return k;
}

// S(I(a0; a1..an; a_{n+1})) from dI = Σ_i I(..â_i..) [dlog(a_{i+1} - a_i) - dlog(a_{i-1} - a_i)], dlog 0 dropped.
const Sym& sym_I(Table& T, const std::vector<Expr>& a, std::map<std::string, Sym>& memo) {
    std::string key = key_of(a);
    auto it = memo.find(key);
    if (it != memo.end()) return it->second;
    Sym out;
    size_t n = a.size() - 2;
    if (n == 0) out[Word{}] = T.ctx->one();
    else if (!is_zero(expand(sub(a[0], a[n + 1])))) {
        for (size_t i = 1; i <= n; ++i) {
            check_deadline();
            std::vector<Expr> b(a);
            b.erase(b.begin() + (long)i);
            const Sym& lower = sym_I(T, b, memo);
            if (lower.empty()) continue;
            Expr up = expand(sub(a[i + 1], a[i])), down = expand(sub(a[i - 1], a[i]));
            if (!is_zero(up))
                for (auto& [w, c] : sym_append(T.ctx, lower, entry_letters(T, up))) sym_add(out, w, c);
            if (!is_zero(down))
                for (auto& [w, c] : sym_append(T.ctx, lower, entry_letters(T, down), -1)) sym_add(out, w, c);
        }
        out = sym_clean(out);
    }
    return memo.emplace(key, std::move(out)).first->second;
}

Sym sym_of(Table& T, const Expr& e, std::map<std::string, Sym>& memo) {
    Context* ctx = T.ctx;
    if (!transcendental(e)) return Sym{{Word{}, e}};
    switch (e.kind()) {
        case Kind::Constant:
            return {};  // pi, EulerGamma, ...: symbol 0
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            Sym out;
            if (!a.constant.is_zero()) out[Word{}] = number(ctx, a.constant);
            for (size_t i = 0; i < a.terms.size(); ++i)
                for (auto& [w, c] : sym_of(T, a.terms[i], memo)) sym_add(out, w, mul(number(ctx, a.coeffs[i]), c));
            return sym_clean(out);
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            Sym out{{Word{}, number(ctx, m.coeff)}};
            for (auto& f : m.factors) {
                out = sym_shuffle(ctx, out, sym_of(T, f, memo));
                if (out.empty()) return out;
            }
            return sym_clean(out);
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            if (is_integer_number(p.exp) && num_of(p.exp).fits_si() && num_of(p.exp).get_si() > 0) {
                Sym base = sym_of(T, p.base, memo), out{{Word{}, ctx->one()}};
                for (long k = 0; k < num_of(p.exp).get_si(); ++k) out = sym_shuffle(ctx, out, base);
                return sym_clean(out);
            }
            break;
        }
        case Kind::Call: {
            auto& c = as<CallNode>(e);
            if (c.head->builtin == Builtin::Log) {
                Sym out;
                for (auto& [l, k] : entry_letters(T, c.args[0])) sym_add(out, Word{l}, integer(ctx, k));
                return out;
            }
            if (c.head->builtin == Builtin::Zeta || c.head->special == Special::MZV) return {};
            if (c.head->builtin == Builtin::PolyLog && is_integer_number(c.args[0]) && num_of(c.args[0]).get_si() >= 1) {
                // S(Li_n(z)) = -(1 - z) ⊗ z ⊗ ... ⊗ z
                long n = num_of(c.args[0]).get_si();
                const Expr& z = c.args[1];
                Sym out{{Word{}, integer(ctx, -1)}};
                out = sym_append(ctx, out, entry_letters(T, expand(sub(ctx->one(), z))));
                for (long k = 1; k < n; ++k) out = sym_append(ctx, out, entry_letters(T, z));
                return sym_clean(out);
            }
            if (c.head->special == Special::MPL) {  // mpl(y, a1..an) = G(a1..an; y) = I(0; an..a1; y)
                std::vector<Expr> a{ctx->zero()};
                for (size_t i = c.args.size(); i-- > 1;) a.push_back(c.args[i]);
                a.push_back(c.args[0]);
                return sym_I(T, a, memo);
            }
            if (c.head->special == Special::HPL) {  // H(a; x) = (-1)^#(a_i = 1) G(a; x), a-notation letters
                std::vector<Expr> a{ctx->zero()};
                long ones = 0;
                for (size_t i = c.args.size(); i-- > 1;) {
                    a.push_back(c.args[i]);
                    if (is_one(c.args[i])) ++ones;
                }
                a.push_back(c.args[0]);
                Sym s = sym_I(T, a, memo);
                if (ones % 2) for (auto& [w, v] : s) v = neg(v);
                return s;
            }
            break;
        }
        default:
            break;
    }
    throw UnsupportedDomainError("symbol: unsupported function " + print_text(e, "surface") +
                                 " (log, polyLog, mpl, hpl, their products and sums)");
}

Expr sym_expr(const Table& T, const Sym& s) {
    std::vector<Expr> terms;
    for (auto& [w, c] : s) {
        std::vector<Expr> ls;
        for (int l : w) ls.push_back(T.letters[(size_t)l]);
        terms.push_back(mul(c, sb(T.ctx, ls)));
    }
    return add(T.ctx, terms);
}

// Σ c SB(...) back to a symbol (entries re-expanded into letters).
Sym parse(Table& T, const Expr& e) {
    Sym out;
    auto term = [&](const Expr& c0, const Expr& t) {
        std::vector<Expr> fs = t.kind() == Kind::Mul ? as<MulNode>(t).factors : std::vector<Expr>{t};
        Expr coef = t.kind() == Kind::Mul ? mul(c0, number(T.ctx, as<MulNode>(t).coeff)) : c0;
        const CallNode* sbc = nullptr;
        std::vector<Expr> rest;
        for (auto& f : fs) {
            if (f.kind() == Kind::Call && as<CallNode>(f).head->name == "SB") {
                if (sbc) throw UnsupportedDomainError("symbol: a product of two SB tensors (use symbol_shuffle)");
                sbc = &as<CallNode>(f);
            } else {
                rest.push_back(f);
            }
        }
        if (!rest.empty()) coef = mul(coef, mul(T.ctx, rest));
        Sym s{{Word{}, coef}};
        if (sbc)
            for (auto& a : sbc->args) s = sym_append(T.ctx, s, entry_letters(T, a));
        for (auto& [w, c] : s) sym_add(out, w, c);
    };
    if (e.kind() == Kind::Add) {
        auto& a = as<AddNode>(e);
        if (!a.constant.is_zero()) out[Word{}] = number(T.ctx, a.constant);
        for (size_t i = 0; i < a.terms.size(); ++i) term(number(T.ctx, a.coeffs[i]), a.terms[i]);
    } else if (!is_zero(e)) {
        term(T.ctx->one(), e);
    }
    return sym_clean(out);
}

// ---------------------------------------------------------------- sampling dlogs mod p

struct Sampler {
    ulong p, pinv;
    std::vector<Expr> vars;
    // dl[a][pt][v] = ∂_v log(letter a) at point pt, mod p
    std::vector<std::vector<std::vector<ulong>>> dl;
    size_t points = 0;
    ulong of(const Num& q) const {
        ulong n = fmpz_fdiv_ui(fmpq_numref(q.re()), p), d = fmpz_fdiv_ui(fmpq_denref(q.re()), p);
        return n_mulmod2_preinv(n, n_invmod(d, p), p, pinv);
    }
    Sampler(const std::vector<Expr>& letters, size_t npts, ulong prime, ulong seed) : p(prime), pinv(n_preinvert_limb(prime)) {
        auto all = free_symbols_set();
        for (auto& l : letters)
            for (auto& v : letter_symbols(l)) all.insert(v);
        vars.assign(all.begin(), all.end());
        std::vector<std::vector<Expr>> der(letters.size());
        for (size_t a = 0; a < letters.size(); ++a)
            for (auto& v : vars) der[a].push_back(together(div(diff(letters[a], v), letters[a])));
        dl.assign(letters.size(), {});
        ulong state = seed;
        auto rnd = [&]() { state = state * 6364136223846793005ULL + 1442695040888963407ULL; return (long)((state >> 33) % 2003) - 1001; };
        Context* ctx = letters.empty() ? Context::default_context() : letters[0].ctx();
        for (size_t tries = 0; points < npts && tries < npts * 20; ++tries) {
            ExprMap<Expr> at;
            for (auto& v : vars) at.emplace(v, number(ctx, Num(rnd(), 97 + (ulong)(rnd() + 1001) % 89)));
            std::vector<std::vector<ulong>> vals(letters.size());
            bool ok = true;
            for (size_t a = 0; a < letters.size() && ok; ++a)
                for (auto& D : der[a]) {
                    Expr v;
                    try { v = substitute(D, at); } catch (const Error&) { ok = false; break; }
                    if (v.kind() != Kind::Number || !num_of(v).is_real()) { ok = false; break; }
                    if (fmpz_fdiv_ui(fmpq_denref(num_of(v).re()), p) == 0) { ok = false; break; }
                    vals[a].push_back(of(num_of(v)));
                }
            if (!ok) continue;
            for (size_t a = 0; a < letters.size(); ++a) dl[a].push_back(vals[a]);
            ++points;
        }
        if (points < npts) throw UnsupportedDomainError("symbol: could not sample the letters (poles everywhere?)");
    }
    size_t m() const { return vars.size(); }
    // the 2-form dlog a ∧ dlog b sampled: components (point, i < j)
    std::vector<ulong> wedge(size_t a, size_t b) const {
        std::vector<ulong> out;
        for (size_t pt = 0; pt < points; ++pt)
            for (size_t i = 0; i < m(); ++i)
                for (size_t j = i + 1; j < m(); ++j) {
                    ulong x = n_mulmod2_preinv(dl[a][pt][i], dl[b][pt][j], p, pinv);
                    ulong y = n_mulmod2_preinv(dl[a][pt][j], dl[b][pt][i], p, pinv);
                    out.push_back(n_submod(x, y, p));
                }
        return out;
    }
};

}  // namespace

Expr sb(Context* ctx, const std::vector<Expr>& letters) {
    return call(ctx->function("SB", (int)letters.size()), letters, ctx);
}

Expr symbol_of(const Expr& e, bool keep_constants) {
    Table T{e.ctx()};
    T.keep_constants = keep_constants;
    std::map<std::string, Sym> memo;
    return sym_expr(T, sym_clean(sym_of(T, e, memo)));
}

std::vector<Expr> alphabet(const Expr& sym) {
    Table T{sym.ctx()};
    Sym s = parse(T, sym);
    std::set<int> used;
    for (auto& [w, c] : s) used.insert(w.begin(), w.end());
    std::vector<Expr> out;
    for (int l : used) out.push_back(T.letters[(size_t)l]);
    return out;
}

Expr symbol_shuffle(const Expr& a, const Expr& b) {
    Table T{a.ctx()};
    return sym_expr(T, sym_clean(sym_shuffle(T.ctx, parse(T, a), parse(T, b))));
}

Expr symbol_derivative(const Expr& sym, const Expr& x) {
    Table T{sym.ctx()};
    Sym s = parse(T, sym), out;
    for (auto& [w, c] : s) {
        if (w.empty()) continue;
        const Expr& l = T.letters[(size_t)w.back()];
        Expr dlog = together(div(diff(l, x), l));
        if (is_zero(dlog)) continue;
        sym_add(out, Word(w.begin(), w.end() - 1), mul(c, dlog));
    }
    return sym_expr(T, sym_clean(out));
}

std::vector<std::pair<Expr, Expr>> last_entries(const Expr& sym) {
    Table T{sym.ctx()};
    Sym s = parse(T, sym);
    std::map<int, Sym> by;
    for (auto& [w, c] : s) {
        if (w.empty()) continue;
        sym_add(by[w.back()], Word(w.begin(), w.end() - 1), c);
    }
    std::vector<std::pair<Expr, Expr>> out;
    for (auto& [l, r] : by) out.push_back({T.letters[(size_t)l], sym_expr(T, sym_clean(r))});
    return out;
}

std::vector<int> integrability_failures(const Expr& sym) {
    Table T{sym.ctx()};
    Sym s = parse(T, sym);
    size_t maxlen = 0;
    for (auto& [w, c] : s) maxlen = std::max(maxlen, w.size());
    if (maxlen < 2) return {};
    ulong p = n_nextprime(UWORD(1) << 61, 1);
    size_t npts = std::max<size_t>(4, T.letters.size() * T.letters.size() / 2 + 2);
    Sampler S(T.letters, std::min<size_t>(npts, 64), p, 12345);
    std::vector<int> bad;
    for (size_t pos = 0; pos + 1 < maxlen; ++pos) {
        std::map<Word, std::vector<ulong>> acc;
        for (auto& [w, c] : s) {
            if (w.size() < pos + 2) continue;
            if (c.kind() != Kind::Number || !num_of(c).is_real())
                throw UnsupportedDomainError("symbol: integrability needs numeric coefficients");
            ulong cv = S.of(num_of(c));
            Word rest(w);
            rest.erase(rest.begin() + (long)pos, rest.begin() + (long)pos + 2);
            auto v = S.wedge((size_t)w[pos], (size_t)w[pos + 1]);
            auto& a = acc[rest];
            if (a.empty()) a.assign(v.size(), 0);
            for (size_t k = 0; k < v.size(); ++k) a[k] = n_addmod(a[k], n_mulmod2_preinv(cv, v[k], p, S.pinv), p);
        }
        bool ok = true;
        for (auto& [r, v] : acc)
            for (ulong x : v)
                if (x) { ok = false; break; }
        if (!ok) bad.push_back((int)pos);
    }
    return bad;
}

std::vector<long> integrable_dimensions(const std::vector<Expr>& letters, int max_weight, const std::vector<Expr>& first) {
    const size_t A = letters.size();
    if (A == 0 || max_weight < 1) return {};
    std::vector<size_t> first_idx;
    if (first.empty()) {
        for (size_t a = 0; a < A; ++a) first_idx.push_back(a);
    } else {
        for (auto& f : first) {
            size_t k = 0;
            while (k < A && !is_zero(expand(sub(letters[k], f)))) ++k;
            if (k == A) throw UnsupportedDomainError("integrable_dimensions: a first entry is not among the letters");
            first_idx.push_back(k);
        }
    }
    std::vector<long> result;
    for (int run = 0; run < 2; ++run) {  // two primes and point sets must agree
        ulong p = n_nextprime((UWORD(1) << 61) + (ulong)run * 1000003, 1);
        Context* ctx = letters[0].ctx();
        (void)ctx;
        size_t probe_pts = 1;
        {
            Sampler tmp(letters, 1, p, 7);
            size_t m = tmp.m();
            size_t comps = m * (m - 1) / 2;
            probe_pts = comps ? (A * A) / comps + 3 : 1;
        }
        Sampler S(letters, probe_pts, p, 99991 + (ulong)run * 7919);
        // W: (A*A) x R, reduced to independent columns
        size_t R = S.points * (S.m() * (S.m() - 1) / 2);
        std::vector<std::vector<ulong>> W(A * A);
        for (size_t b = 0; b < A; ++b)
            for (size_t a = 0; a < A; ++a) W[b * A + a] = R ? S.wedge(b, a) : std::vector<ulong>{};
        std::vector<size_t> cols;
        if (R) {
            nmod_mat_t Wt;
            nmod_mat_init(Wt, (slong)R, (slong)(A * A), p);  // transpose: pivots = independent components
            for (size_t r = 0; r < R; ++r)
                for (size_t ba = 0; ba < A * A; ++ba) nmod_mat_entry(Wt, r, ba) = W[ba][r];
            // independent rows of Wt = independent components; use rref of Wt^T-equivalent by checking rank greedily
            nmod_mat_t Wm;
            nmod_mat_init(Wm, (slong)(A * A), (slong)R, p);
            for (size_t ba = 0; ba < A * A; ++ba)
                for (size_t r = 0; r < R; ++r) nmod_mat_entry(Wm, ba, r) = W[ba][r];
            nmod_mat_rref(Wm);
            for (slong i = 0, j = 0; i < (slong)(A * A) && j < (slong)R; ++j)
                if (nmod_mat_entry(Wm, i, j)) { cols.push_back((size_t)j); ++i; }
            nmod_mat_clear(Wm);
            nmod_mat_clear(Wt);
        }
        // weight 1
        std::vector<std::vector<ulong>> Mprev;  // H_(k-1) basis in H_(k-2) x A coordinates
        size_t dprev2 = 1;
        std::vector<std::vector<ulong>> M1;
        for (size_t l = 0; l < first_idx.size(); ++l) {
            std::vector<ulong> v(A, 0);
            v[first_idx[l]] = 1;
            M1.push_back(v);
        }
        std::vector<long> dims{(long)M1.size()};
        Mprev = M1;
        for (int k = 2; k <= max_weight; ++k) {
            check_deadline();
            size_t dprev = Mprev.size();
            size_t n = dprev * A;
            size_t rows = dprev2 * cols.size();
            if (n == 0) { dims.push_back(0); continue; }
            nmod_mat_t C, X;
            nmod_mat_init(C, (slong)std::max<size_t>(rows, 1), (slong)n, p);
            // condition: Σ_{i,a} c_(i,a) Σ_b Mprev[i][(j,b)] W[(b,a)][col] = 0 for every j, col
            for (size_t i = 0; i < dprev; ++i)
                for (size_t j = 0; j < dprev2; ++j)
                    for (size_t b = 0; b < A; ++b) {
                        ulong mij = Mprev[i][j * A + b];
                        if (!mij) continue;
                        for (size_t a = 0; a < A; ++a)
                            for (size_t ci = 0; ci < cols.size(); ++ci) {
                                ulong w = W[b * A + a][cols[ci]];
                                if (!w) continue;
                                ulong& e = nmod_mat_entry(C, j * cols.size() + ci, i * A + a);
                                e = n_addmod(e, n_mulmod2_preinv(mij, w, p, S.pinv), p);
                            }
                    }
            nmod_mat_init(X, (slong)n, (slong)n, p);
            slong nullity = nmod_mat_nullspace(X, C);
            std::vector<std::vector<ulong>> Mk((size_t)nullity, std::vector<ulong>(n));
            for (slong c = 0; c < nullity; ++c)
                for (size_t r = 0; r < n; ++r) Mk[(size_t)c][r] = nmod_mat_entry(X, r, c);
            nmod_mat_clear(C);
            nmod_mat_clear(X);
            dims.push_back((long)nullity);
            dprev2 = dprev;
            Mprev = std::move(Mk);
        }
        if (run == 0) result = dims;
        else if (result != dims)
            throw Error("InternalError", "E_INTERNAL", "integrable_dimensions: two primes disagree (resample)");
    }
    return result;
}

}  // namespace symbols
}  // namespace wolfsymb
