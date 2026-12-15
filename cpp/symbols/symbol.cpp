#include "symbols/symbol.hpp"
#include "core/cite.hpp"

#include <algorithm>
#include <functional>
#include <map>
#include <memory>
#include <set>

#include <flint/fmpq_mat.h>
#include <flint/fmpz_factor.h>
#include <flint/fmpz_mat.h>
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

// ---------------------------------------------------------------- sampling dlogs (exact), reduced mod p on demand

struct Sampler {
    std::vector<Expr> vars;
    // dl[a][pt][v] = ∂_v log(letter a) at point pt (exact rationals)
    std::vector<std::vector<std::vector<Num>>> dl;
    size_t points = 0;
    Sampler(const std::vector<Expr>& letters, ulong seed) {
        auto all = free_symbols_set();
        for (auto& l : letters)
            for (auto& v : letter_symbols(l)) all.insert(v);
        vars.assign(all.begin(), all.end());
        const size_t A = letters.size(), comps = m() * (m() - 1) / 2;
        const size_t npts = comps ? (A * A) / comps + 3 : 0;
        std::vector<std::vector<Expr>> der(A);
        for (size_t a = 0; a < A; ++a)
            for (auto& v : vars) der[a].push_back(together(div(diff(letters[a], v), letters[a])));
        dl.assign(A, {});
        ulong state = seed;
        auto rnd = [&]() { state = state * 6364136223846793005ULL + 1442695040888963407ULL; return (long)((state >> 33) % 2003) - 1001; };
        Context* ctx = letters.empty() ? Context::default_context() : letters[0].ctx();
        for (size_t tries = 0; points < npts && tries < npts * 20; ++tries) {
            ExprMap<Expr> at;
            for (auto& v : vars) at.emplace(v, number(ctx, Num(rnd(), 97 + (ulong)(rnd() + 1001) % 89)));
            std::vector<std::vector<Num>> vals(A);
            bool ok = true;
            for (size_t a = 0; a < A && ok; ++a)
                for (auto& D : der[a]) {
                    Expr v;
                    try { v = substitute(D, at); } catch (const Error&) { ok = false; break; }
                    if (v.kind() != Kind::Number || !num_of(v).is_real()) { ok = false; break; }
                    vals[a].push_back(num_of(v));
                }
            if (!ok) continue;
            for (size_t a = 0; a < A; ++a) dl[a].push_back(std::move(vals[a]));
            ++points;
        }
        if (points < npts) throw UnsupportedDomainError("symbol: could not sample the letters (poles everywhere?)");
    }
    size_t m() const { return vars.size(); }
};

// a rational mod p; false when p divides the denominator
bool reduce_mod(const fmpq_t q, ulong p, ulong pinv, ulong& out) {
    ulong d = fmpz_fdiv_ui(fmpq_denref(q), p);
    if (!d) return false;
    out = n_mulmod2_preinv(fmpz_fdiv_ui(fmpq_numref(q), p), n_invmod(d, p), p, pinv);
    return true;
}

// The integrability data mod p: W[b*A + a] = dlog b ∧ dlog a sampled, and the independent components `cols`.
struct ModWedge {
    ulong p = 0, pinv = 0;
    std::vector<std::vector<ulong>> W;
    std::vector<size_t> cols;
    bool ok = true;
    ModWedge(const Sampler& S, size_t A, ulong prime) : p(prime), pinv(n_preinvert_limb(prime)) {
        const size_t m = S.m();
        std::vector<std::vector<std::vector<ulong>>> d(A);
        for (size_t a = 0; a < A && ok; ++a)
            for (size_t pt = 0; pt < S.points && ok; ++pt) {
                d[a].emplace_back();
                for (size_t v = 0; v < m && ok; ++v) {
                    ulong x;
                    ok = reduce_mod(S.dl[a][pt][v].re(), p, pinv, x);
                    d[a].back().push_back(x);
                }
            }
        if (!ok) return;
        const size_t R = S.points * (m * (m - 1) / 2);
        W.assign(A * A, {});
        for (size_t b = 0; b < A; ++b)
            for (size_t a = 0; a < A; ++a) {
                auto& out = W[b * A + a];
                for (size_t pt = 0; pt < S.points; ++pt)
                    for (size_t i = 0; i < m; ++i)
                        for (size_t j = i + 1; j < m; ++j)
                            out.push_back(n_submod(n_mulmod2_preinv(d[b][pt][i], d[a][pt][j], p, pinv),
                                                   n_mulmod2_preinv(d[b][pt][j], d[a][pt][i], p, pinv), p));
            }
        if (!R) return;
        nmod_mat_t Wm;
        nmod_mat_init(Wm, (slong)(A * A), (slong)R, p);
        for (size_t ba = 0; ba < A * A; ++ba)
            for (size_t r = 0; r < R; ++r) nmod_mat_entry(Wm, ba, r) = W[ba][r];
        nmod_mat_rref(Wm);
        for (slong i = 0, j = 0; i < (slong)(A * A) && j < (slong)R; ++j)
            if (nmod_mat_entry(Wm, i, j)) { cols.push_back((size_t)j); ++i; }
        nmod_mat_clear(Wm);
    }
};

using Rows = std::vector<std::vector<ulong>>;

// rank of the rows restricted to the given columns
long rank_on(const Rows& M, const std::vector<size_t>& cols, ulong p) {
    if (M.empty() || cols.empty()) return 0;
    nmod_mat_t X;
    nmod_mat_init(X, (slong)M.size(), (slong)cols.size(), p);
    for (size_t i = 0; i < M.size(); ++i)
        for (size_t c = 0; c < cols.size(); ++c) nmod_mat_entry(X, i, c) = M[i][cols[c]];
    long r = nmod_mat_rank(X);
    nmod_mat_clear(X);
    return r;
}

// Constraint indices resolved against the letters.
struct Spec {
    size_t A = 0;
    std::vector<size_t> first;                              // sorted
    std::vector<char> last_ok;                              // per letter
    std::vector<std::pair<size_t, size_t>> initial, adjacent;  // forbidden (b, a): b then a
};

size_t letter_index(const std::vector<Expr>& letters, const Expr& f, const char* what) {
    for (size_t k = 0; k < letters.size(); ++k)
        if (letters[k] == f || is_zero(together(sub(letters[k], f)))) return k;
    throw UnsupportedDomainError(std::string("integrable symbols: ") + what + " is not among the letters");
}

Spec make_spec(const std::vector<Expr>& letters, const SymbolConstraints& c) {
    Spec s;
    s.A = letters.size();
    if (c.first_entries.empty())
        for (size_t a = 0; a < s.A; ++a) s.first.push_back(a);
    else
        for (auto& f : c.first_entries) s.first.push_back(letter_index(letters, f, "a first entry"));
    std::sort(s.first.begin(), s.first.end());
    s.first.erase(std::unique(s.first.begin(), s.first.end()), s.first.end());
    s.last_ok.assign(s.A, c.last_entries.empty() ? 1 : 0);
    for (auto& f : c.last_entries) s.last_ok[letter_index(letters, f, "a last entry")] = 1;
    for (auto& pr : c.initial_forbidden)
        s.initial.emplace_back(letter_index(letters, pr.first, "a Steinmann letter"),
                               letter_index(letters, pr.second, "a Steinmann letter"));
    for (auto& pr : c.adjacent_forbidden)
        s.adjacent.emplace_back(letter_index(letters, pr.first, "an adjacency letter"),
                                letter_index(letters, pr.second, "an adjacency letter"));
    return s;
}

// H_1 in letter coordinates.
Rows weight_one(const Spec& s, ulong) {
    Rows M;
    for (size_t f : s.first) {
        std::vector<ulong> v(s.A, 0);
        v[f] = 1;
        M.push_back(std::move(v));
    }
    return M;
}

// H_k (k >= 2) as the RREF rows of its basis in H_(k-1) ⊗ A coordinates, from Mprev = H_(k-1) in H_(k-2) ⊗ A
// coordinates (dprev2 = dim H_(k-2), 1 for k = 2).
Rows next_space(const ModWedge& Wd, const Spec& s, const Rows& Mprev, size_t dprev2, int k) {
    const size_t A = s.A, dprev = Mprev.size(), n = dprev * A, nc = Wd.cols.size();
    const ulong p = Wd.p;
    if (n == 0) return {};
    std::vector<std::pair<size_t, size_t>> forb = s.adjacent;
    if (k == 2) forb.insert(forb.end(), s.initial.begin(), s.initial.end());
    const size_t rows = dprev2 * nc + dprev2 * forb.size();
    nmod_mat_t C, X;
    nmod_mat_init(C, (slong)std::max<size_t>(rows, 1), (slong)n, p);
    // integrability of the last two entries: Σ_{i,a} c_(i,a) Σ_b Mprev[i][(j,b)] W[(b,a)][col] = 0
    for (size_t i = 0; i < dprev; ++i)
        for (size_t j = 0; j < dprev2; ++j)
            for (size_t b = 0; b < A; ++b) {
                ulong mij = Mprev[i][j * A + b];
                if (!mij) continue;
                for (size_t a = 0; a < A; ++a)
                    for (size_t ci = 0; ci < nc; ++ci) {
                        ulong w = Wd.W[b * A + a][Wd.cols[ci]];
                        if (!w) continue;
                        ulong& e = nmod_mat_entry(C, j * nc + ci, i * A + a);
                        e = n_addmod(e, n_mulmod2_preinv(mij, w, p, Wd.pinv), p);
                    }
                // forbidden pairs (b, a): the coefficient of (basis_j of H_(k-2)) ⊗ b ⊗ a vanishes
                for (size_t f = 0; f < forb.size(); ++f)
                    if (forb[f].first == b) {
                        ulong& e = nmod_mat_entry(C, dprev2 * nc + j * forb.size() + f, i * A + forb[f].second);
                        e = n_addmod(e, mij, p);
                    }
            }
    nmod_mat_init(X, (slong)n, (slong)n, p);
    slong nullity = nmod_mat_nullspace(X, C);
    Rows out;
    if (nullity > 0) {
        nmod_mat_t Y;
        nmod_mat_init(Y, nullity, (slong)n, p);
        for (slong c = 0; c < nullity; ++c)
            for (size_t r = 0; r < n; ++r) nmod_mat_entry(Y, c, r) = nmod_mat_entry(X, r, c);
        nmod_mat_rref(Y);
        out.assign((size_t)nullity, std::vector<ulong>(n));
        for (slong c = 0; c < nullity; ++c)
            for (size_t r = 0; r < n; ++r) out[(size_t)c][r] = nmod_mat_entry(Y, c, r);
        nmod_mat_clear(Y);
    }
    nmod_mat_clear(C);
    nmod_mat_clear(X);
    return out;
}

// dimension of the weight-k space (rows in H_(k-1) ⊗ A coordinates, or letters for k = 1) with allowed last entries
long last_restricted(const Spec& s, const Rows& M, size_t dprev, ulong p) {
    std::vector<size_t> bad;
    for (size_t i = 0; i < dprev; ++i)
        for (size_t a = 0; a < s.A; ++a)
            if (!s.last_ok[a]) bad.push_back(i * s.A + a);
    return (long)M.size() - rank_on(M, bad, p);
}

ulong nth_prime(int t) { return n_nextprime((UWORD(1) << 61) + (ulong)t * 1000003, 1); }

}  // namespace

Expr sb(Context* ctx, const std::vector<Expr>& letters) {
    return call(ctx->function("SB", (int)letters.size()), letters, ctx);
}

Expr symbol_of(const Expr& e, bool keep_constants) {
    WOLFSYMB_CITE("Goncharov2005");
    WOLFSYMB_CITE("GSVV2010");
    WOLFSYMB_CITE("DuhrGanglRhodes2012");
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
    const size_t A = T.letters.size();
    Sampler S(T.letters, 12345);
    int t = 0;
    for (; t < 8; ++t) {
        ModWedge probe(S, A, nth_prime(t));
        if (probe.ok) break;
    }
    ModWedge Wd(S, A, nth_prime(t));
    const ulong p = Wd.p;
    std::vector<int> bad;
    for (size_t pos = 0; pos + 1 < maxlen; ++pos) {
        std::map<Word, std::vector<ulong>> acc;
        for (auto& [w, c] : s) {
            if (w.size() < pos + 2) continue;
            if (c.kind() != Kind::Number || !num_of(c).is_real())
                throw UnsupportedDomainError("symbol: integrability needs numeric coefficients");
            ulong cv;
            if (!reduce_mod(num_of(c).re(), p, Wd.pinv, cv)) throw Error("InternalError", "E_INTERNAL", "symbol: unlucky prime");
            Word rest(w);
            rest.erase(rest.begin() + (long)pos, rest.begin() + (long)pos + 2);
            const auto& v = Wd.W[(size_t)w[pos] * A + (size_t)w[pos + 1]];
            auto& a = acc[rest];
            if (a.empty()) a.assign(v.size(), 0);
            for (size_t k = 0; k < v.size(); ++k) a[k] = n_addmod(a[k], n_mulmod2_preinv(cv, v[k], p, Wd.pinv), p);
        }
        bool ok = true;
        for (auto& [r, v] : acc)
            for (ulong x : v)
                if (x) { ok = false; break; }
        if (!ok) bad.push_back((int)pos);
    }
    return bad;
}

std::vector<long> integrable_dimensions(const std::vector<Expr>& letters, int max_weight, const SymbolConstraints& c) {
    const size_t A = letters.size();
    if (A == 0 || max_weight < 1) return {};
    Spec spec = make_spec(letters, c);
    Sampler S(letters, 99991);
    std::vector<long> result;
    int runs = 0;
    for (int t = 0; t < 8 && runs < 2; ++t) {  // two primes must agree
        ModWedge Wd(S, A, nth_prime(t));
        if (!Wd.ok) continue;
        Rows M = weight_one(spec, Wd.p);
        std::vector<long> dims{last_restricted(spec, M, 1, Wd.p)};
        size_t dprev2 = 1;
        for (int k = 2; k <= max_weight; ++k) {
            check_deadline();
            size_t dprev = M.size();
            Rows Mk = next_space(Wd, spec, M, dprev2, k);
            dims.push_back(last_restricted(spec, Mk, dprev, Wd.p));
            dprev2 = dprev;
            M = std::move(Mk);
        }
        if (runs++ == 0) result = dims;
        else if (result != dims)
            throw Error("InternalError", "E_INTERNAL", "integrable_dimensions: two primes disagree (resample)");
    }
    if (runs < 2) throw Error("InternalError", "E_INTERNAL", "integrable_dimensions: no good prime");
    return result;
}

std::vector<long> integrable_dimensions(const std::vector<Expr>& letters, int max_weight,
                                        const std::vector<Expr>& first_entries) {
    SymbolConstraints c;
    c.first_entries = first_entries;
    return integrable_dimensions(letters, max_weight, c);
}

namespace {

// A rational matrix (rows) reconstructed from its RREF images modulo several primes.
using QRows = std::vector<std::vector<Num>>;

ulong red_num(const Num& q, ulong p, ulong pinv) {
    ulong x;
    if (!reduce_mod(q.re(), p, pinv, x)) throw Error("InternalError", "E_INTERNAL", "symbols: unlucky prime");
    return x;
}

bool reducible(const QRows& Q, ulong p) {
    for (auto& r : Q)
        for (auto& q : r)
            if (fmpz_fdiv_ui(fmpq_denref(q.re()), p) == 0) return false;
    return true;
}

Rows reduce_rows(const QRows& Q, ulong p) {
    ulong pinv = n_preinvert_limb(p);
    Rows M(Q.size());
    for (size_t i = 0; i < Q.size(); ++i)
        for (auto& q : Q[i]) M[i].push_back(red_num(q, p, pinv));
    return M;
}

std::vector<size_t> pivots(const Rows& M) {
    std::vector<size_t> piv;
    for (auto& r : M) {
        size_t j = 0;
        while (j < r.size() && !r[j]) ++j;
        piv.push_back(j);
    }
    return piv;
}

// H_1, ..., H_w over Q (each in RREF, in H_(k-1) ⊗ A coordinates; H_1 in letter coordinates).
std::vector<QRows> exact_spaces(const std::vector<Expr>& letters, int w, const Spec& spec) {
    const size_t A = letters.size();
    Sampler S(letters, 99991);
    std::vector<QRows> H;
    {
        QRows H1;
        for (size_t f : spec.first) {
            std::vector<Num> v(A, Num(0));
            v[f] = Num(1);
            H1.push_back(std::move(v));
        }
        H.push_back(std::move(H1));
    }
    std::map<int, std::unique_ptr<ModWedge>> wedges;
    auto wedge = [&](int t) -> ModWedge& {
        auto& u = wedges[t];
        if (!u) u = std::make_unique<ModWedge>(S, A, nth_prime(t));
        return *u;
    };
    for (int k = 2; k <= w; ++k) {
        check_deadline();
        const size_t dprev2 = k == 2 ? 1 : H[(size_t)k - 3].size();
        // CRT over primes until the rational reconstruction is stable
        fmpz_t mod;
        fmpz_init_set_ui(mod, 1);
        std::vector<std::vector<fmpz>> acc;  // flint fmpz as plain slongs (initialised to 0)
        std::vector<size_t> piv;
        size_t best = SIZE_MAX;
        QRows last;
        bool have_last = false, done = false;
        for (int t = 0; t < 60 && !done; ++t) {
            ModWedge& Wd = wedge(t);
            if (!Wd.ok || !reducible(H.back(), Wd.p) || (k > 2 && !reducible(H[(size_t)k - 3], Wd.p))) continue;
            Rows Mk = next_space(Wd, spec, reduce_rows(H.back(), Wd.p), dprev2, k);
            auto pv = pivots(Mk);
            if (Mk.size() > best) continue;  // unlucky prime: the nullity jumped
            if (Mk.size() < best || pv != piv) {
                if (Mk.size() == best && pv > piv) continue;
                for (auto& r : acc)
                    for (auto& z : r) fmpz_clear(&z);
                acc.assign(Mk.size(), std::vector<fmpz>(Mk.empty() ? 0 : Mk[0].size()));
                for (auto& r : acc)
                    for (auto& z : r) fmpz_init(&z);
                fmpz_one(mod);
                best = Mk.size();
                piv = pv;
                have_last = false;
            }
            for (size_t i = 0; i < Mk.size(); ++i)
                for (size_t j = 0; j < Mk[i].size(); ++j) fmpz_CRT_ui(&acc[i][j], &acc[i][j], mod, Mk[i][j], Wd.p, 0);
            fmpz_mul_ui(mod, mod, Wd.p);
            QRows Q(acc.size());
            bool ok = true;
            fmpq_t q;
            fmpq_init(q);
            for (size_t i = 0; i < acc.size() && ok; ++i)
                for (size_t j = 0; j < acc[i].size() && ok; ++j) {
                    ok = fmpq_reconstruct_fmpz(q, &acc[i][j], mod);
                    Q[i].push_back(Num::rational(fmpq_numref(q), fmpq_denref(q)));
                }
            fmpq_clear(q);
            if (ok && have_last && Q.size() == last.size()) {
                done = true;
                for (size_t i = 0; i < Q.size() && done; ++i)
                    for (size_t j = 0; j < Q[i].size() && done; ++j)
                        if (fmpq_equal(Q[i][j].re(), last[i][j].re()) == 0) done = false;
            }
            if (ok) { last = std::move(Q); have_last = true; }
        }
        for (auto& r : acc)
            for (auto& z : r) fmpz_clear(&z);
        fmpz_clear(mod);
        if (!done) throw Error("InternalError", "E_INTERNAL", "integrable_basis: rational reconstruction did not stabilise");
        H.push_back(std::move(last));
    }
    return H;
}

}  // namespace

std::vector<Expr> integrable_basis(const std::vector<Expr>& letters, int weight, const SymbolConstraints& c,
                                   size_t max_terms) {
    if (letters.empty() || weight < 1) return {};
    Context* ctx = letters[0].ctx();
    Spec spec = make_spec(letters, c);
    auto H = exact_spaces(letters, weight, spec);
    const size_t A = letters.size();
    // expand to words, weight by weight
    using Lin = std::map<Word, Num>;
    std::vector<Lin> E;
    for (auto& r : H[0]) {
        Lin l;
        for (size_t a = 0; a < A; ++a)
            if (!r[a].is_zero()) l[Word{(int)a}] = r[a];
        E.push_back(std::move(l));
    }
    for (int k = 2; k <= weight; ++k) {
        std::vector<Lin> Ek;
        size_t total = 0;
        for (auto& r : H[(size_t)k - 1]) {
            Lin l;
            for (size_t j = 0; j < r.size(); ++j) {
                if (r[j].is_zero()) continue;
                size_t i = j / A;
                int a = (int)(j % A);
                for (auto& [wd, cf] : E[i]) {
                    Word nw(wd);
                    nw.push_back(a);
                    auto it = l.find(nw);
                    Num add = cf * r[j];
                    if (it == l.end()) l.emplace(std::move(nw), add);
                    else {
                        it->second = it->second + add;
                        if (it->second.is_zero()) l.erase(it);
                    }
                }
            }
            total += l.size();
            if (total > max_terms) throw UnsupportedDomainError("integrable_basis: the expanded basis exceeds max_terms");
            Ek.push_back(std::move(l));
        }
        E = std::move(Ek);
    }
    // keep the elements with allowed last entries: the subspace of span(E) with no forbidden last letter
    std::vector<Expr> out;
    bool restricted = false;
    for (char ok : spec.last_ok) restricted |= !ok;
    if (restricted) {
        // solve over Q: combinations Σ x_i E_i whose forbidden-last-entry words cancel
        std::map<Word, size_t> badw;
        for (auto& l : E)
            for (auto& [wd, cf] : l)
                if (!spec.last_ok[(size_t)wd.back()] && !badw.count(wd)) badw.emplace(wd, badw.size());
        fmpq_mat_t B;
        fmpq_mat_init(B, (slong)std::max<size_t>(badw.size(), 1), (slong)E.size());
        for (size_t i = 0; i < E.size(); ++i)
            for (auto& [wd, cf] : E[i]) {
                auto it = badw.find(wd);
                if (it != badw.end()) fmpq_set(fmpq_mat_entry(B, it->second, i), cf.re());
            }
        fmpz_mat_t N;
        // nullspace over Q via the row-scaled integer form
        fmpz_mat_init(N, fmpq_mat_nrows(B), fmpq_mat_ncols(B));
        std::vector<fmpz> den((size_t)fmpq_mat_nrows(B));
        for (auto& z : den) fmpz_init(&z);
        fmpq_mat_get_fmpz_mat_rowwise(N, den.data(), B);
        for (auto& z : den) fmpz_clear(&z);
        fmpz_mat_t K;
        fmpz_mat_init(K, (slong)E.size(), (slong)E.size());
        slong nul = fmpz_mat_nullspace(K, N);
        // canonical form: the RREF of the kernel vectors (as rows) over Q
        fmpq_mat_t Kr;
        fmpq_mat_init(Kr, std::max<slong>(nul, 1), (slong)E.size());
        for (slong cidx = 0; cidx < nul; ++cidx)
            for (size_t i = 0; i < E.size(); ++i) fmpz_set(fmpq_mat_entry_num(Kr, cidx, i), fmpz_mat_entry(K, i, cidx));
        if (nul > 0) fmpq_mat_rref(Kr, Kr);
        std::vector<Lin> R;
        for (slong cidx = 0; cidx < nul; ++cidx) {
            Lin l;
            for (size_t i = 0; i < E.size(); ++i) {
                if (fmpq_is_zero(fmpq_mat_entry(Kr, cidx, i))) continue;
                Num xi = Num::rational(fmpq_numref(fmpq_mat_entry(Kr, cidx, i)), fmpq_denref(fmpq_mat_entry(Kr, cidx, i)));
                for (auto& [wd, cf] : E[i]) {
                    auto it = l.find(wd);
                    Num add = xi * cf;
                    if (it == l.end()) l.emplace(wd, add);
                    else {
                        it->second = it->second + add;
                        if (it->second.is_zero()) l.erase(it);
                    }
                }
            }
            R.push_back(std::move(l));
        }
        fmpq_mat_clear(Kr);
        fmpz_mat_clear(K);
        fmpz_mat_clear(N);
        fmpq_mat_clear(B);
        E = std::move(R);
    }
    for (auto& l : E) {
        std::vector<Expr> terms;
        for (auto& [wd, cf] : l) {
            std::vector<Expr> ls;
            for (int a : wd) ls.push_back(letters[(size_t)a]);
            terms.push_back(mul(number(ctx, cf), sb(ctx, ls)));
        }
        out.push_back(add(ctx, terms));
    }
    return out;
}
// ---------------------------------------------------------------- lifting symbols to functions (fibration basis)

namespace {

// A lifted function: Σ c Π_j G(w_j; x_j), one word per variable (empty = 1).
using Words = std::vector<std::vector<Expr>>;
bool words_less(const Words& a, const Words& b) {
    if (a.size() != b.size()) return a.size() < b.size();
    for (size_t j = 0; j < a.size(); ++j) {
        if (a[j].size() != b[j].size()) return a[j].size() < b[j].size();
        for (size_t i = 0; i < a[j].size(); ++i) {
            int c = compare(a[j][i], b[j][i]);
            if (c) return c < 0;
        }
    }
    return false;
}
using Lin = std::map<Words, Expr, bool (*)(const Words&, const Words&)>;

struct Lifter {
    Context* ctx;
    std::vector<Expr> vars;

    Sym symbol(Table& T, const Lin& F) const {
        std::map<std::string, Sym> memo;
        Sym out;
        for (auto& [ws, c] : F) {
            Sym t{{Word{}, c}};
            for (size_t j = 0; j < ws.size(); ++j) {
                if (ws[j].empty()) continue;
                std::vector<Expr> a{ctx->zero()};  // G(a1..an; x) = I(0; an..a1; x)
                for (size_t i = ws[j].size(); i-- > 0;) a.push_back(ws[j][i]);
                a.push_back(vars[j]);
                t = sym_shuffle(ctx, t, sym_I(T, a, memo));
                if (t.empty()) break;
            }
            for (auto& [w, v] : t) sym_add(out, w, v);
        }
        return sym_clean(out);
    }

    static void acc(Lin& F, const Words& w, const Expr& c) {
        auto it = F.find(w);
        if (it == F.end()) F.emplace(w, c);
        else it->second = add(it->second, c);
    }

    // a function of vars[k..] whose symbol is `sym` (modulo functions with vanishing symbol)
    Lin lift(const Expr& sym, size_t k) {
        check_deadline();
        Lin res(words_less);
        Table T{ctx};
        Sym s = parse(T, sym);
        if (s.empty()) return res;
        if (k == vars.size()) {
            if (s.size() == 1 && s.begin()->first.empty()) {
                res.emplace(Words(vars.size()), s.begin()->second);
                return res;
            }
            throw UnsupportedDomainError("lift_symbol: the symbol is not integrable or depends on variables not listed (" +
                                         print_text(sym_expr(T, s), "surface").substr(0, 200) + ")");
        }
        const Expr& x = vars[k];
        // group by the last letter: ∂_x F = Σ_l F_l ∂_x log l, with l = p (x - a) linear in x
        std::map<int, Sym> by;
        for (auto& [w, c] : s)
            if (!w.empty() && depends_on(T.letters[(size_t)w.back()], x)) sym_add(by[w.back()], Word(w.begin(), w.end() - 1), c);
        for (auto& [l, part] : by) {
            const Expr& L = T.letters[(size_t)l];
            Expr p = together(diff(L, x));
            if (depends_on(p, x))
                throw UnsupportedDomainError("lift_symbol: the letter " + print_text(L, "surface") + " is not linear in " +
                                             print_text(x, "surface") + " (the alphabet is not linearly reducible in this order)");
            ExprMap<Expr> at0{{x, ctx->zero()}};
            Expr a = together(neg(div(substitute(L, at0), p)));
            // ∫_0^x F_l(t) dt/(t - a): G(w; t) -> G(a, w; x)
            for (auto& [ws, c] : lift(sym_expr(T, sym_clean(part)), k)) {
                Words nw(ws);
                nw[k].insert(nw[k].begin(), a);
                acc(res, nw, c);
            }
        }
        Sym rem = s;
        for (auto& [w, c] : symbol(T, res)) sym_add(rem, w, neg(c));
        rem = sym_clean(rem);
        for (auto& [w, c] : rem)
            for (int l : w)
                if (depends_on(T.letters[(size_t)l], x))
                    throw UnsupportedDomainError("lift_symbol: the symbol is not integrable (the remainder still depends on " +
                                                 print_text(x, "surface") + ")");
        if (!rem.empty())
            for (auto& [ws, c] : lift(sym_expr(T, rem), k + 1)) acc(res, ws, c);
        return res;
    }
};

}  // namespace

Expr lift_symbol(const Expr& sym, const std::vector<Expr>& vars) {
    WOLFSYMB_CITE("DuhrGanglRhodes2012");
    Context* ctx = sym.ctx();
    for (auto& v : vars)
        if (v.kind() != Kind::Symbol) throw UnsupportedDomainError("lift_symbol: the variables must be symbols");
    Lifter L{ctx, vars};
    const Head* mplh = ctx->function("mpl", -1);
    std::vector<Expr> terms;
    for (auto& [ws, c] : L.lift(sym, 0)) {
        if (is_zero(c)) continue;
        std::vector<Expr> fs{c};
        for (size_t j = 0; j < ws.size(); ++j) {
            if (ws[j].empty()) continue;
            std::vector<Expr> args{vars[j]};
            args.insert(args.end(), ws[j].begin(), ws[j].end());
            fs.push_back(call(mplh, args, ctx));
        }
        terms.push_back(mul(ctx, fs));
    }
    return add(ctx, terms);
}

// ---------------------------------------------------------------- the coaction on multiple polylogarithms

namespace {

bool same_point(const Expr& a, const Expr& b) { return a == b || is_zero(together(sub(a, b))); }

// G(w; z), shuffle-regularised: G(w; 0) = 0 for |w| >= 1, and a leading run of letters equal to z (divergent at the
// upper endpoint) is removed with the shuffle identity and G(z; z) = 0; trailing zeros are left to mpl.
Expr g_reg(Context* ctx, const std::vector<Expr>& w, const Expr& z) {
    if (w.empty()) return ctx->one();
    if (is_zero(z)) return ctx->zero();
    if (!same_point(w[0], z)) {
        std::vector<Expr> a{z};
        a.insert(a.end(), w.begin(), w.end());
        return call(ctx->function("mpl", -1), a, ctx);
    }
    // w = z^k r: G(z) G(z^(k-1) r) = k G(z^k r) + Σ (z inserted later), so G(z^k r) = -(1/k) Σ_later
    std::vector<Expr> rest(w.begin() + 1, w.end());
    size_t k = 1;
    while (k < w.size() && same_point(w[k], z)) ++k;
    std::vector<Expr> terms;
    for (size_t pos = k; pos <= rest.size(); ++pos) {
        std::vector<Expr> s(rest.begin(), rest.begin() + (long)pos);
        s.push_back(z);
        s.insert(s.end(), rest.begin() + (long)pos, rest.end());
        terms.push_back(g_reg(ctx, s, z));
    }
    return mul(number(ctx, Num(-1, (ulong)k)), add(ctx, terms));
}

// I(a; w; b) = Σ_j (-1)^j G(w1..wj; a) G(wn..w(j+1); b) (path composition through 0 and path reversal)
Expr i_reg(Context* ctx, const Expr& a, const std::vector<Expr>& w, const Expr& b) {
    if (w.empty()) return ctx->one();
    if (same_point(a, b)) return ctx->zero();
    std::vector<Expr> rv(w.rbegin(), w.rend());
    if (is_zero(a)) return g_reg(ctx, rv, b);
    std::vector<Expr> terms;
    for (size_t j = 0; j <= w.size(); ++j) {
        std::vector<Expr> u(w.begin(), w.begin() + (long)j), v(w.rbegin(), w.rend() - (long)j);
        Expr t = mul(g_reg(ctx, u, a), g_reg(ctx, v, b));
        terms.push_back(j % 2 ? neg(t) : t);
    }
    return add(ctx, terms);
}

struct Key {
    Expr left, right;
    int wr;
};
bool key_less(const Key& a, const Key& b) {
    if (a.wr != b.wr) return a.wr < b.wr;
    int c = compare(a.left, b.left);
    if (c) return c < 0;
    return compare(a.right, b.right) < 0;
}
using Tensor = std::map<Key, Expr, bool (*)(const Key&, const Key&)>;

// split an expanded expression into (numeric-or-rational coefficient, transcendental monomial)
std::vector<std::pair<Expr, Expr>> monomials(Context* ctx, const Expr& e0) {
    Expr e = expand(e0);
    std::vector<std::pair<Expr, Expr>> out;
    auto one = [&](const Expr& c0, const Expr& t) {
        Expr c = c0;
        std::vector<Expr> keep;
        std::vector<Expr> fs = t.kind() == Kind::Mul ? as<MulNode>(t).factors : std::vector<Expr>{t};
        if (t.kind() == Kind::Mul) c = mul(c, number(ctx, as<MulNode>(t).coeff));
        for (auto& f : fs) {
            if (transcendental(f)) keep.push_back(f);
            else c = mul(c, f);
        }
        out.emplace_back(c, keep.empty() ? ctx->one() : mul(ctx, keep));
    };
    if (e.kind() == Kind::Add) {
        auto& A = as<AddNode>(e);
        if (!A.constant.is_zero()) out.emplace_back(number(ctx, A.constant), ctx->one());
        for (size_t i = 0; i < A.terms.size(); ++i) one(number(ctx, A.coeffs[i]), A.terms[i]);
    } else if (!is_zero(e)) {
        one(ctx->one(), e);
    }
    return out;
}

// de Rham right factors: π and even zeta values vanish (the second entry is taken modulo iπ)
bool de_rham_zero(const Expr& m) {
    for (const Expr& n : postorder(m)) {
        if (n.kind() == Kind::Constant && as<ConstantNode>(n).id == ConstantId::Pi) return true;
        if (n.kind() == Kind::Call && as<CallNode>(n).head->builtin == Builtin::Zeta && is_integer_number(as<CallNode>(n).args[0]) &&
            num_of(as<CallNode>(n).args[0]).get_si() % 2 == 0)
            return true;
    }
    return false;
}

struct Coaction {
    Context* ctx;
    int right_weight;  // -1: all

    void put(Tensor& T, const Expr& L, const Expr& R, int wr, const Expr& c) const {
        if (is_zero(c)) return;
        if (right_weight >= 0 && wr > right_weight) return;  // weights only grow under products
        for (auto& [cl, ml] : monomials(ctx, L))
            for (auto& [cr, mr] : monomials(ctx, R)) {
                if (wr > 0 && de_rham_zero(mr)) continue;
                Expr cc = mul(ctx, {c, cl, cr});
                Key k{ml, mr, wr};
                auto it = T.find(k);
                if (it == T.end()) T.emplace(k, cc);
                else {
                    it->second = add(it->second, cc);
                    if (is_zero(expand(it->second))) T.erase(it);
                }
            }
    }
    Tensor unit(const Expr& c) const {
        Tensor T(key_less);
        put(T, ctx->one(), ctx->one(), 0, c);
        return T;
    }
    Tensor product(const Tensor& A, const Tensor& B) const {
        Tensor T(key_less);
        for (auto& [ka, ca] : A)
            for (auto& [kb, cb] : B) put(T, mul(ka.left, kb.left), mul(ka.right, kb.right), ka.wr + kb.wr, mul(ca, cb));
        return T;
    }
    // Goncharov: Δ I(a0; a1..an; a(n+1)) = Σ_(subsets) I(a0; a_S; a(n+1)) ⊗ Π_p I(a_(i_p); ..; a_(i_(p+1)))
    Tensor iterated(const std::vector<Expr>& a) const {
        const size_t n = a.size() - 2;
        if (n > 20) throw UnsupportedDomainError("coaction: weight above 20");
        Tensor T(key_less);
        for (unsigned long mask = 0; mask < (1UL << n); ++mask) {
            std::vector<size_t> S{0};
            std::vector<Expr> sel;
            for (size_t i = 1; i <= n; ++i)
                if (mask >> (i - 1) & 1) { S.push_back(i); sel.push_back(a[i]); }
            S.push_back(n + 1);
            int wr = (int)(n - sel.size());
            Expr L = i_reg(ctx, a[0], sel, a[n + 1]);
            if (is_zero(L)) continue;
            std::vector<Expr> rs;
            bool zero = false;
            for (size_t p = 0; p + 1 < S.size() && !zero; ++p) {
                std::vector<Expr> seg(a.begin() + (long)S[p] + 1, a.begin() + (long)S[p + 1]);
                Expr f = i_reg(ctx, a[S[p]], seg, a[S[p + 1]]);
                if (is_zero(f)) zero = true;
                rs.push_back(f);
            }
            if (zero) continue;
            put(T, L, mul(ctx, rs), wr, ctx->one());
        }
        return T;
    }
    Tensor of(const Expr& e) const {
        check_deadline();
        if (!transcendental(e)) return unit(e);
        switch (e.kind()) {
            case Kind::Constant: {
                Tensor T(key_less);
                put(T, e, ctx->one(), 0, ctx->one());  // Δ(π) = π ⊗ 1
                return T;
            }
            case Kind::Add: {
                auto& A = as<AddNode>(e);
                Tensor T = unit(number(ctx, A.constant));
                for (size_t i = 0; i < A.terms.size(); ++i)
                    for (auto& [k, c] : of(A.terms[i])) put(T, k.left, k.right, k.wr, mul(number(ctx, A.coeffs[i]), c));
                return T;
            }
            case Kind::Mul: {
                auto& M = as<MulNode>(e);
                Tensor T = unit(number(ctx, M.coeff));
                for (auto& f : M.factors) T = product(T, of(f));
                return T;
            }
            case Kind::Pow: {
                auto& P = as<PowNode>(e);
                if (is_integer_number(P.exp) && num_of(P.exp).fits_si() && num_of(P.exp).get_si() > 0) {
                    Tensor b = of(P.base), T = unit(ctx->one());
                    for (long k = 0; k < num_of(P.exp).get_si(); ++k) T = product(T, b);
                    return T;
                }
                break;
            }
            case Kind::Call: {
                auto& c = as<CallNode>(e);
                if (c.head->builtin == Builtin::Log) {
                    Tensor T(key_less);
                    put(T, e, ctx->one(), 0, ctx->one());
                    put(T, ctx->one(), e, 1, ctx->one());
                    return T;
                }
                if (c.head->builtin == Builtin::Zeta && c.args.size() == 1 && is_integer_number(c.args[0])) {
                    Tensor T(key_less);
                    put(T, e, ctx->one(), 0, ctx->one());
                    long n = num_of(c.args[0]).get_si();
                    if (n % 2) put(T, ctx->one(), e, (int)n, ctx->one());
                    return T;
                }
                if (c.head->builtin == Builtin::PolyLog && is_integer_number(c.args[0]) && num_of(c.args[0]).get_si() >= 1) {
                    long n = num_of(c.args[0]).get_si();  // Li_n(z) = -G(0^(n-1), 1; z) = -I(0; 1, 0^(n-1); z)
                    std::vector<Expr> a{ctx->zero(), ctx->one()};
                    for (long k = 1; k < n; ++k) a.push_back(ctx->zero());
                    a.push_back(c.args[1]);
                    Tensor T(key_less);
                    for (auto& [k, v] : iterated(a)) put(T, k.left, k.right, k.wr, neg(v));
                    return T;
                }
                if (c.head->special == Special::MPL || c.head->special == Special::HPL) {
                    std::vector<Expr> a{ctx->zero()};
                    long ones = 0;
                    for (size_t i = c.args.size(); i-- > 1;) {
                        a.push_back(c.args[i]);
                        if (c.head->special == Special::HPL && is_one(c.args[i])) ++ones;
                    }
                    a.push_back(c.args[0]);
                    Tensor T = iterated(a);
                    if (ones % 2)
                        for (auto& [k, v] : T) v = neg(v);
                    return T;
                }
                break;
            }
            default:
                break;
        }
        throw UnsupportedDomainError("coaction: unsupported function " + print_text(e, "surface") +
                                     " (log, polyLog, mpl, hpl, zeta(n), π, their products and sums)");
    }
};

}  // namespace

Expr coaction(const Expr& F, int right_weight) {
    WOLFSYMB_CITE("Goncharov2005");
    WOLFSYMB_CITE("Duhr2012Hopf");
    Context* ctx = F.ctx();
    Coaction C{ctx, right_weight};
    const Head* ct = ctx->function("CT", 2);
    std::vector<Expr> terms;
    for (auto& [k, c] : C.of(F)) {
        if (right_weight >= 0 && k.wr != right_weight) continue;
        Expr cc = together(c);
        if (is_zero(cc)) continue;
        terms.push_back(mul(cc, call(ct, {k.left, k.right}, ctx)));
    }
    return add(ctx, terms);
}

}  // namespace symbols
}  // namespace wolfsymb
