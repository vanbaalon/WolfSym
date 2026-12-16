#include "polylog/svhpl.hpp"
#include "polylog/ssum.hpp"

#include <algorithm>
#include <functional>
#include <mutex>
#include <set>

#include "core/cite.hpp"
#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "expr/traits.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "mzv/svmzv.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"
#include "polylog/hplalg.hpp"
#include "polylog/polylog.hpp"
#include "polylog/rules.hpp"
#include "polylog/svgpl.hpp"

namespace wolfsymb {

namespace {

using Word = SVWord;
using NSer = std::map<Word, Expr>;  // noncommutative series in x0 (letter 0), x1 (letter 1)
using Form = std::map<std::pair<Word, Word>, Expr>;  // sum c H(u; z) H(v; zb)

struct NotSingleValued : Error {
    explicit NotSingleValued(const std::string& m) : Error("UnsupportedDomainError", "E_NOT_SINGLE_VALUED", m) {}
};

std::recursive_mutex& mu() {
    static auto& m = *new std::recursive_mutex;
    return m;
}

Context* C() { return Context::default_context(); }

bool conv_g(const std::string& conv) {
    if (conv == "H" || conv == "HPL" || conv == "h") return false;
    if (conv == "G" || conv == "g" || conv == "MPL") return true;
    throw UnsupportedDomainError("svhpl: the convention is \"H\" (svhpl, f_1 = 1/(1 - z)) or \"G\" (svmpl, 1/(z - 1))");
}

long wsign(const Word& w) { return sv_ones(w) % 2 ? -1 : 1; }

Word rev(const Word& w) { return Word(w.rbegin(), w.rend()); }
Word cat(const Word& a, const Word& b) {
    Word w = a;
    w.insert(w.end(), b.begin(), b.end());
    return w;
}
Word slice(const Word& w, size_t i, size_t j) { return Word(w.begin() + (long)i, w.begin() + (long)j); }

Expr H(Context* ctx, const Expr& x, const Word& w) {
    if (w.empty()) return ctx->one();
    std::vector<Expr> a{x};
    for (int l : w) a.push_back(integer(ctx, l));
    return call(ctx->function("hpl", -1), a, ctx);
}

Expr conj_of(const Expr& z) { return call(z.ctx()->builtin(Builtin::Conjugate), {z}, z.ctx()); }

bool has_denominator(const Expr& e) {
    for (const Expr& n : postorder(e))
        if (n.kind() == Kind::Pow) {
            auto& p = as<PowNode>(n);
            if (!is_number(p.base) && (!is_number(p.exp) || num_of(p.exp).compare(Num(0)) < 0)) return true;
        }
    return false;
}

// Coefficients: MZVs reduced, rational functions of the other symbols in lowest terms.
Expr simp(const Expr& c) {
    if (is_zero(c) || is_number(c)) return c;
    Expr r = expand(c);
    if (has_denominator(r)) return cancel(together(r));
    return zeta_reduce(r);
}

bool zero_coeff(const Expr& c) { return is_zero(c) || is_zero(simp(c)); }

void nadd(NSer& s, const Word& w, const Expr& c) {
    if (is_zero(c)) return;
    auto it = s.find(w);
    if (it == s.end()) s.emplace(w, c);
    else it->second = add(it->second, c);
}

void clean(NSer& s, bool reduce) {
    for (auto it = s.begin(); it != s.end();) {
        it->second = reduce ? zeta_reduce(expand(it->second)) : expand(it->second);
        it = is_zero(it->second) ? s.erase(it) : std::next(it);
    }
}

NSer nmul(const NSer& a, const NSer& b, size_t N) {
    NSer out;
    for (auto& [u, cu] : a)
        for (auto& [v, cv] : b) {
            if (u.size() + v.size() > N) continue;
            nadd(out, cat(u, v), mul(cu, cv));
        }
    clean(out, false);
    return out;
}

NSer ninverse(const NSer& s, size_t N) {  // constant term 1: sum_k (1 - S)^k
    Context* ctx = C();
    NSer one{{Word{}, ctx->one()}}, d;
    for (auto& [w, c] : s)
        if (!w.empty()) d.emplace(w, neg(c));
    NSer out = one, p = one;
    for (size_t k = 1; k <= N; ++k) {
        p = nmul(p, d, N);
        if (p.empty()) break;
        for (auto& [w, c] : p) nadd(out, w, c);
    }
    clean(out, false);
    return out;
}

std::vector<Word> words_upto(size_t N) {
    std::vector<Word> out{{}};
    size_t start = 0;
    for (size_t k = 1; k <= N; ++k) {
        size_t end = out.size();
        for (size_t i = start; i < end; ++i)
            for (int l : {0, 1}) {
                Word v = out[i];
                v.push_back(l);
                out.push_back(v);
            }
        start = end;
    }
    return out;
}

long factorial(long k) {
    long f = 1;
    for (long i = 2; i <= k; ++i) f *= i;
    return f;
}

std::map<Word, long> shuffle2(const Word& a, const Word& b) {
    std::map<Word, long> out;
    Word cur;
    std::function<void(size_t, size_t)> rec = [&](size_t i, size_t j) {
        if (i == a.size() && j == b.size()) { out[cur] += 1; return; }
        if (i < a.size()) { cur.push_back(a[i]); rec(i + 1, j); cur.pop_back(); }
        if (j < b.size()) { cur.push_back(b[j]); rec(i, j + 1); cur.pop_back(); }
    };
    rec(0, 0);
    return out;
}

std::map<Word, long> shuffle_all(const std::vector<Word>& ws) {
    std::map<Word, long> lin{{Word{}, 1}};
    for (auto& w : ws) {
        std::map<Word, long> next;
        for (auto& [u, m] : lin)
            for (auto& [v, m2] : shuffle2(u, w)) next[v] += m * m2;
        lin = std::move(next);
    }
    return lin;
}

// quasi-shuffle of index lists (strict nested sums with a common upper bound)
std::map<std::vector<int>, long> stuffle(const std::vector<int>& a, const std::vector<int>& b) {
    std::map<std::vector<int>, long> out;
    std::vector<int> cur;
    std::function<void(size_t, size_t)> rec = [&](size_t i, size_t j) {
        if (i == a.size() && j == b.size()) { out[cur] += 1; return; }
        if (i < a.size()) { cur.push_back(a[i]); rec(i + 1, j); cur.pop_back(); }
        if (j < b.size()) { cur.push_back(b[j]); rec(i, j + 1); cur.pop_back(); }
        if (i < a.size() && j < b.size()) { cur.push_back(a[i] + b[j]); rec(i + 1, j + 1); cur.pop_back(); }
    };
    rec(0, 0);
    return out;
}

// ---------------------------------------------------------------- cached tables

struct Tables {
    size_t N = 0;
    NSer y1;
    std::map<Word, std::vector<std::pair<Word, Expr>>> R;  // [L~_Y(zb)]_b = sum c H(v; zb)
    std::map<Word, std::vector<std::tuple<Word, Word, Expr>>> E;
    std::map<Word, Expr> at1;
    std::map<std::string, std::map<Word, SVLin>> T;
    std::map<Word, std::map<std::pair<int, Word>, Num>> trail;
};

Tables& tab() {
    static auto& t = *new Tables;
    return t;
}

Expr zeta_word(const Word& w) { return w.empty() ? C()->one() : hpl_at_one(w); }  // shuffle-regularised H(w; 1)

std::map<Word, NSer> images(const NSer& y1, const std::vector<Word>& words, size_t N) {
    Context* ctx = C();
    std::map<Word, NSer> img;
    img[Word{}] = NSer{{Word{}, ctx->one()}};
    NSer x0{{Word{0}, ctx->one()}};
    for (auto& w : words) {
        if (w.empty()) continue;
        check_deadline();
        img[w] = nmul(img.at(slice(w, 0, w.size() - 1)), w.back() == 0 ? x0 : y1, N);
    }
    return img;
}

void ensure(size_t N) {
    Tables& T = tab();
    if (N <= T.N) return;
    Context* ctx = C();
    std::vector<Word> words = words_upto(N);
    NSer Z;
    for (auto& w : words) {
        Expr c = zeta_word(w);
        if (!is_zero(c)) Z.emplace(w, c);
    }
    NSer x1{{Word{1}, ctx->one()}};
    NSer rhs = nmul(nmul(ninverse(Z, N), x1, N), Z, N);  // Z^-1 x1 Z
    clean(rhs, true);
    NSer y1 = x1;
    std::map<Word, NSer> img;
    for (size_t it = 0; it < N + 3; ++it) {
        check_deadline();
        img = images(y1, words, N);
        NSer ZY;  // Z~(x0, y1)
        for (auto& [u, c] : Z)
            for (auto& [v, cv] : img.at(rev(u))) nadd(ZY, v, mul(c, cv));
        clean(ZY, true);
        NSer next = nmul(nmul(ninverse(ZY, N), rhs, N), ZY, N);
        clean(next, true);
        bool same = next.size() == y1.size();
        if (same)
            for (auto& [w, c] : next) {
                auto f = y1.find(w);
                if (f == y1.end() || !(f->second == c)) { same = false; break; }
            }
        y1 = std::move(next);
        if (same) break;
    }
    img = images(y1, words, N);
    std::map<Word, std::vector<std::pair<Word, Expr>>> R;
    for (auto& v : words)
        for (auto& [b, c] : img.at(rev(v))) R[b].push_back({v, zeta_reduce(c)});
    T.y1 = std::move(y1);
    T.R = std::move(R);
    T.N = N;
}

const std::vector<std::tuple<Word, Word, Expr>>& expansion(const Word& w) {
    WOLFSYMB_CITE("Brown2004svmpl");
    WOLFSYMB_CITE("DixonDuhrPennington2012");
    Tables& T = tab();
    auto it = T.E.find(w);
    if (it != T.E.end()) return it->second;
    ensure(w.size());
    std::vector<std::tuple<Word, Word, Expr>> out;
    for (size_t cut = 0; cut <= w.size(); ++cut) {
        Word u = slice(w, 0, cut), b = slice(w, cut, w.size());
        auto r = T.R.find(b);
        if (r == T.R.end()) continue;
        for (auto& [v, c] : r->second) out.emplace_back(u, v, c);
    }
    return T.E.emplace(w, std::move(out)).first->second;
}


Expr at_one_h(const Word& w) {
    Tables& T = tab();
    auto it = T.at1.find(w);
    if (it != T.at1.end()) return it->second;
    Context* ctx = C();
    std::vector<Expr> parts;
    for (auto& [u, v, c] : expansion(w)) parts.push_back(mul(ctx, {c, zeta_word(u), zeta_word(v)}));
    Expr r = zeta_reduce(expand(add(ctx, parts)));
    return T.at1.emplace(w, r).first->second;
}

void lin_add(SVLin& a, const Word& w, const Expr& c) {
    if (is_zero(c)) return;
    auto it = a.find(w);
    if (it == a.end()) a.emplace(w, c);
    else it->second = add(it->second, c);
}

SVLin lin_clean(SVLin a) {
    for (auto it = a.begin(); it != a.end();) {
        it->second = simp(it->second);
        it = is_zero(it->second) ? a.erase(it) : std::next(it);
    }
    return a;
}

// L_w(phi(z)) = sum c_v L_v(z) (H convention), phi one of the elementary maps
const SVLin& table(const std::string& kind, const Word& w);

SVLin compose(const SVLin& a, const std::string& kind) {
    SVLin out;
    for (auto& [v, c] : a)
        for (auto& [u, d] : table(kind, v)) lin_add(out, u, mul(c, d));
    return lin_clean(out);
}

const SVLin& table(const std::string& kind, const Word& w) {
    WOLFSYMB_CITE("Brown2004svmpl");
    WOLFSYMB_CITE("DixonDuhrPennington2012");
    WOLFSYMB_CITE("Schnetz2014graphical");
    Tables& T = tab();
    auto& memo = T.T[kind];
    auto it = memo.find(w);
    if (it != memo.end()) return it->second;
    Context* ctx = C();
    SVLin out;
    if (kind == "id" || w.empty()) {
        out[w] = ctx->one();
    } else if (kind == "conj") {  // L_w(zb) = sum c H(u; zb) H(v; z): the holomorphic part is u = empty
        for (auto& [u, v, c] : expansion(w))
            if (u.empty()) lin_add(out, v, c);
        out = lin_clean(out);
    } else if (kind == "1-1/z") {
        out = compose(table("1-z", w), "1/z");
    } else if (kind == "1/(1-z)") {
        out = compose(table("1/z", w), "1-z");
    } else {
        // d/dz L_{a w'}(phi) = f_a(phi) phi' L_{w'}(phi) = sum_b alpha_{ab} f_b(z) L_{w'}(phi)
        std::vector<std::pair<int, long>> alpha;
        int a = w[0];
        if (kind == "1-z") alpha = a == 0 ? std::vector<std::pair<int, long>>{{1, -1}} : std::vector<std::pair<int, long>>{{0, -1}};
        else if (kind == "1/z") alpha = a == 0 ? std::vector<std::pair<int, long>>{{0, -1}} : std::vector<std::pair<int, long>>{{0, 1}, {1, 1}};
        else if (kind == "z/(z-1)") alpha = a == 0 ? std::vector<std::pair<int, long>>{{0, 1}, {1, 1}} : std::vector<std::pair<int, long>>{{1, -1}};
        else throw UnsupportedDomainError("sv_transform: the map is \"1-z\", \"1/z\", \"z/(z-1)\", \"1-1/z\", \"1/(1-z)\" or \"conj\"");
        SVLin inner = table(kind, slice(w, 1, w.size()));
        for (auto& [v, c] : inner)
            for (auto& [b, sg] : alpha) {
                Word bv{b};
                bv.insert(bv.end(), v.begin(), v.end());
                lin_add(out, bv, mul(integer(ctx, sg), c));
            }
        // the constant: at z = 0 for 1 - z (L_w(1) regularised; the right side vanishes), at z = 1 for 1/z
        if (kind == "1-z") {
            lin_add(out, Word{}, at_one_h(w));
        } else if (kind == "1/z") {
            std::vector<Expr> k{at_one_h(w)};
            for (auto& [v, c] : out) k.push_back(neg(mul(c, at_one_h(v))));
            lin_add(out, Word{}, add(ctx, k));
        }
        out = lin_clean(out);
    }
    return memo.emplace(w, std::move(out)).first->second;
}

// H(w; x) = sum_j log(x)^j sum c H(u; x), u without trailing zeros: (j, u) -> c
const std::map<std::pair<int, Word>, Num>& trail(const Word& w) {
    Tables& T = tab();
    auto it = T.trail.find(w);
    if (it != T.trail.end()) return it->second;
    std::map<std::pair<int, Word>, Num> out;
    size_t k = 0;
    while (k < w.size() && w[w.size() - 1 - k] == 0) ++k;
    if (k == 0) {
        out[{0, w}] = Num(1);
    } else if (k == w.size()) {
        out[{(int)k, Word{}}] = Num(1) / Num(factorial((long)k));
    } else {
        // H_0 H_{w'} = sum_{y in 0 ш w'} m_y H_y, and w = w' 0 appears k times
        Word wp = slice(w, 0, w.size() - 1);
        for (auto& [ju, c] : trail(wp)) out[{ju.first + 1, ju.second}] += c;
        for (auto& [y, m] : shuffle2(Word{0}, wp)) {
            if (y == w) continue;
            for (auto& [ju, c] : trail(y)) out[ju] += Num(-m) * c;
        }
        for (auto& [ju, c] : out) c = c / Num((long)k);
        for (auto i = out.begin(); i != out.end();) i = i->second.is_zero() ? out.erase(i) : std::next(i);
    }
    return T.trail.emplace(w, std::move(out)).first->second;
}

std::vector<int> m_notation(const Word& u) {  // u ends in 1: 0^(m1-1) 1 0^(m2-1) 1 ...
    std::vector<int> m;
    int run = 0;
    for (int l : u) {
        ++run;
        if (l == 1) { m.push_back(run); run = 0; }
    }
    if (run) throw UnsupportedDomainError("hpl_coefficient: the word has trailing zeros (its expansion has logarithms)");
    return m;
}

Word word_of_m(const std::vector<int>& m) {
    Word w;
    for (int x : m) {
        if (x < 1) throw UnsupportedDomainError("zSum: the indices must be positive integers");
        for (int i = 1; i < x; ++i) w.push_back(0);
        w.push_back(1);
    }
    return w;
}

// ---------------------------------------------------------------- expressions

bool letters01(const CallNode& c, Word& w) {
    std::vector<int> a;
    if (!polylog_indices(c.args, 1, a)) return false;
    for (int l : a)
        if (l != 0 && l != 1) {
            if (c.head->special == Special::SVMPL) return false;  // general letters: svgpl.cpp
            throw UnsupportedDomainError(c.head->name + ": the letters are 0 and 1");
        }
    w = a;
    return true;
}

// a factor of a product as H(w; x) with x = z (side 0) or zb (side 1), times sign
bool hfactor(const Expr& f, const Expr& z, const Expr& zb, int& side, Word& w, long& sign) {
    if (f.kind() != Kind::Call) return false;
    auto& c = as<CallNode>(f);
    if (c.head->is_derivative()) return false;
    auto which = [&](const Expr& x) { return x == z ? 0 : x == zb ? 1 : -1; };
    if (c.head->special == Special::HPL) {
        side = which(c.args[0]);
        if (side < 0) return false;
        std::vector<int> a;
        if (!polylog_indices(c.args, 1, a)) return false;
        for (int l : a)
            if (l != 0 && l != 1) throw UnsupportedDomainError("sv_reduce: HPLs with the letter -1 are not single-valued HPLs");
        w = a;
        sign = 1;
        return true;
    }
    if (c.head->builtin != Builtin::Log || c.args.size() != 1) return false;
    const Expr& u = c.args[0];
    side = which(u);
    if (side >= 0) { w = {0}; sign = 1; return true; }
    if (u.kind() == Kind::Add) {
        auto& a = as<AddNode>(u);
        if (a.constant == Num(1) && a.terms.size() == 1 && a.coeffs[0] == Num(-1)) {
            side = which(a.terms[0]);
            if (side >= 0) { w = {1}; sign = -1; return true; }
        }
    }
    return false;
}

std::vector<std::pair<Num, Expr>> terms_of(const Expr& e) {
    std::vector<std::pair<Num, Expr>> out;
    if (e.kind() == Kind::Add) {
        auto& a = as<AddNode>(e);
        if (!a.constant.is_zero()) out.push_back({a.constant, e.ctx()->one()});
        for (size_t i = 0; i < a.terms.size(); ++i) out.push_back({a.coeffs[i], a.terms[i]});
    } else if (!is_zero(e)) {
        out.push_back({Num(1), e});
    }
    return out;
}

std::vector<std::pair<Expr, long>> factors_of(const Expr& t, Num& coeff) {
    std::vector<std::pair<Expr, long>> out;
    std::vector<Expr> fs;
    if (t.kind() == Kind::Mul) {
        coeff = coeff * as<MulNode>(t).coeff;
        fs = as<MulNode>(t).factors;
    } else if (t.kind() == Kind::Number) {
        coeff = coeff * num_of(t);
    } else {
        fs = {t};
    }
    for (auto& f : fs) {
        if (f.kind() == Kind::Pow) {
            auto& p = as<PowNode>(f);
            if (is_integer_number(p.exp) && num_of(p.exp).fits_si() && num_of(p.exp).get_si() > 0) {
                out.push_back({p.base, num_of(p.exp).get_si()});
                continue;
            }
        }
        out.push_back({f, 1});
    }
    return out;
}

bool depends(const Expr& f, const Expr& z, const Expr& zb) {
    if (depends_on(f, z)) return true;
    return zb && zb.kind() == Kind::Symbol && depends_on(f, zb);
}

Expr zbar_of(const Expr& z, const Expr& zb) { return zb ? zb : conj_of(z); }

// the expanded expression as sum c H(u; z) H(v; zb)
Form to_form(const Expr& e, const Expr& z, const Expr& zb) {
    Context* ctx = e.ctx();
    Form out;
    for (auto& [k, t] : terms_of(e)) {
        Num coeff = k;
        std::vector<Word> ws[2];
        long sign = 1;
        std::vector<Expr> rest;
        for (auto& [f, p] : factors_of(t, coeff)) {
            int side;
            Word w;
            long sg;
            if (hfactor(f, z, zb, side, w, sg)) {
                for (long i = 0; i < p; ++i) { ws[side].push_back(w); sign *= sg; }
                continue;
            }
            if (depends(f, z, zb))
                throw UnsupportedDomainError("sv_reduce: the factor " + print_text(f, "surface") +
                                             " is not an HPL of z or of its conjugate (nor a coefficient free of z)");
            rest.push_back(p == 1 ? f : pow_si(f, p));
        }
        Expr c = mul(number(ctx, coeff * Num(sign)), mul(ctx, rest));
        auto U = shuffle_all(ws[0]), V = shuffle_all(ws[1]);
        for (auto& [u, mu_] : U)
            for (auto& [v, mv] : V) {
                auto key = std::make_pair(u, v);
                Expr term = mul(integer(ctx, mu_ * mv), c);
                auto it = out.find(key);
                if (it == out.end()) out.emplace(key, term);
                else it->second = add(it->second, term);
            }
    }
    return out;
}

SVLin reduce_form(Form f) {
    Context* ctx = C();
    SVLin a;
    for (auto& [uv, c] : f)
        if (uv.second.empty() && !zero_coeff(c)) a[uv.first] = c;
    for (auto& [w, c] : a)
        for (auto& [u, v, d] : expansion(w)) {
            auto key = std::make_pair(u, v);
            Expr term = neg(mul(c, d));
            auto it = f.find(key);
            if (it == f.end()) f.emplace(key, term);
            else it->second = add(it->second, term);
        }
    for (auto& [uv, c] : f)
        if (!zero_coeff(c)) {
            auto word = [](const Word& w) {
                if (w.empty()) return std::string("1");
                std::string r = "H(";
                for (size_t i = 0; i < w.size(); ++i) r += (i ? "," : "") + std::to_string(w[i]);
                return r + ")";
            };
            throw NotSingleValued("sv_reduce: the expression is not single-valued (the term " + word(uv.first) + "(z) " +
                                  word(uv.second) + "(zb) is left over)");
        }
    (void)ctx;
    return lin_clean(a);
}

// classify g as phi(z) or phi(zb) for the six maps: kind ("id" included) and whether it is antiholomorphic
bool classify(const Expr& g, const Expr& z, const Expr& zb, std::string& kind, bool& anti) {
    Context* ctx = g.ctx();
    if (!depends(g, z, zb)) return false;
    Expr sig = symbol(ctx, "svZbarInternal");
    Expr g1 = map_bottom_up(g, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        if (r.kind() == Kind::Call && as<CallNode>(r).head->builtin == Builtin::Conjugate) {
            const Expr& x = as<CallNode>(r).args[0];
            if (x == z) return sig;
            if (!has_kind(x, Kind::Call)) return replace(x, z, sig);  // a rational function of z
        }
        return r;
    });
    if (zb && zb.kind() == Kind::Symbol) g1 = replace(g1, zb, sig);
    bool hz = depends_on(g1, z), hs = depends_on(g1, sig);
    if (hz == hs) return false;
    anti = hs;
    Expr x = anti ? sig : z, one = ctx->one();
    std::vector<std::pair<std::string, Expr>> cands{
        {"id", x}, {"1-z", sub(one, x)}, {"1/z", pow_si(x, -1)}, {"z/(z-1)", div(x, sub(x, one))},
        {"1-1/z", sub(one, pow_si(x, -1))}, {"1/(1-z)", pow_si(sub(one, x), -1)}};
    for (auto& [k, cand] : cands) {
        Expr d = sub(g1, cand);
        bool zero = is_zero(d);
        if (!zero) {
            try { zero = is_zero(cancel(together(d))); } catch (const Error&) { zero = false; }
        }
        if (zero) { kind = k; return true; }
    }
    return false;
}

SVLin lin_of_map(const Word& w, const std::string& kind, bool anti) {
    if (!anti) return table(kind, w);
    if (kind == "id") return table("conj", w);
    return compose(table(kind, w), "conj");
}

Expr scale_lin_expr(Context* ctx, const SVLin& f, const Expr& z, const std::string& conv, long sign) {
    Expr e = sv_lin_expr(ctx, f, z, conv);
    return sign == 1 ? e : neg(e);
}

}  // namespace

// ---------------------------------------------------------------- public: words, heads

int sv_ones(const SVWord& w) { return (int)std::count(w.begin(), w.end(), 1); }

std::vector<SVWord> sv_word_orbit(const SVWord& w) {
    SVWord s;
    for (int l : w) s.push_back(1 - l);
    std::set<SVWord> o{w, rev(w), s, rev(s)};
    return std::vector<SVWord>(o.begin(), o.end());
}

SVWord sv_canonical_word(const SVWord& w) {
    auto o = sv_word_orbit(w);
    return *std::min_element(o.begin(), o.end());
}

bool sv_call(const Expr& e, Expr& z, SVWord& w, long& sign) {
    if (e.kind() != Kind::Call) return false;
    auto& c = as<CallNode>(e);
    if (c.head->is_derivative() || (c.head->special != Special::SVHPL && c.head->special != Special::SVMPL)) return false;
    if (!letters01(c, w)) return false;
    z = c.args[0];
    sign = c.head->special == Special::SVMPL ? wsign(w) : 1;
    return true;
}

Expr sv_head(Context* ctx, const Expr& z, const SVWord& w, const std::string& conv) {
    std::vector<Expr> a{z};
    for (int l : w) a.push_back(integer(ctx, l));
    return call(ctx->function(conv_g(conv) ? "svmpl" : "svhpl", -1), a, ctx);
}

Expr sv_lin_expr(Context* ctx, const SVLin& f, const Expr& z, const std::string& conv) {
    bool g = conv_g(conv);
    std::vector<Expr> parts;
    for (auto& [v, c] : f) {
        Expr h = sv_head(ctx, z, v, conv);
        parts.push_back(mul(g && wsign(v) < 0 ? neg(c) : c, h));
    }
    return add(ctx, parts);
}

std::vector<std::tuple<SVWord, SVWord, Expr>> sv_expansion(const SVWord& w) {
    for (int l : w)
        if (l != 0 && l != 1) throw UnsupportedDomainError("svhpl: the letters are 0 and 1");
    std::lock_guard<std::recursive_mutex> lock(mu());
    return expansion(w);
}

Expr sv_expanded(const SVWord& w, const Expr& z, const Expr& zb, const std::string& conv) {
    Context* ctx = z.ctx();
    long s = conv_g(conv) ? wsign(w) : 1;
    Expr zbe = zbar_of(z, zb);
    std::vector<Expr> parts;
    for (auto& [u, v, c] : sv_expansion(w)) parts.push_back(mul(ctx, {c, H(ctx, z, u), H(ctx, zbe, v)}));
    Expr r = add(ctx, parts);
    return expand(s == 1 ? r : neg(r));
}

Expr svhpl(const std::vector<int>& word, const Expr& z) { return sv_expanded(word, z, Expr(), "H"); }

namespace {
Expr sv_expand_at(const Expr& e, const Expr& z, const Expr& zb) {
    return map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        Expr x;
        SVWord w;
        long s;
        if (!sv_call(r, x, w, s)) return r;
        Expr v = sv_expanded(w, x, z && x == z ? zb : Expr(), "H");
        return s == 1 ? v : neg(v);
    });
}
}  // namespace

Expr sv_expand(const Expr& e, const Expr& zb) { return sv_expand_at(e, Expr(), zb); }

Expr sv_shuffle(const Expr& e) {
    Context* ctx = e.ctx();
    return map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        if (r.kind() != Kind::Mul && r.kind() != Kind::Pow) return r;
        Num coeff(1);
        struct G { Expr z; std::vector<SVWord> ws; long sign = 1; bool all_g = true; };
        std::vector<G> groups;
        std::vector<Expr> rest;
        for (auto& [f, p] : factors_of(r, coeff)) {
            Expr z;
            SVWord w;
            long s;
            if (!sv_call(f, z, w, s)) {
                rest.push_back(p == 1 ? f : pow_si(f, p));
                continue;
            }
            size_t g = 0;
            while (g < groups.size() && !(groups[g].z == z)) ++g;
            if (g == groups.size()) groups.push_back({z, {}, 1, true});
            for (long i = 0; i < p; ++i) {
                groups[g].ws.push_back(w);
                groups[g].sign *= s;
            }
            groups[g].all_g = groups[g].all_g && as<CallNode>(f).head->special == Special::SVMPL;
        }
        bool any = false;
        for (auto& g : groups) any = any || g.ws.size() >= 2;
        if (!any) return r;
        std::vector<Expr> parts{number(ctx, coeff)};
        for (auto& x : rest) parts.push_back(x);
        for (auto& g : groups) {
            SVLin lin;
            for (auto& [u, m] : shuffle_all(g.ws)) lin_add(lin, u, integer(ctx, m * g.sign));
            parts.push_back(sv_lin_expr(ctx, lin, g.z, g.all_g ? "G" : "H"));
        }
        return expand(mul(ctx, parts));
    });
}

// ---------------------------------------------------------------- reduction

SVLin sv_coefficients(const Expr& e, const Expr& z, const Expr& zb, const std::string& conv) {
    bool g = conv_g(conv);
    std::lock_guard<std::recursive_mutex> lock(mu());
    Expr e1 = expand(sv_shuffle(sv_rewrite(e, z, zb)));
    // fast path: a linear combination of svhpl/svmpl(z, .)
    SVLin lin;
    bool linear = true;
    Context* ctx = e.ctx();
    for (auto& [k, t] : terms_of(e1)) {
        Num coeff = k;
        Word w;
        long sign = 1;
        int heads = 0;
        std::vector<Expr> rest;
        for (auto& [f, p] : factors_of(t, coeff)) {
            Expr x;
            Word fw;
            long s;
            if (p == 1 && sv_call(f, x, fw, s) && x == z) {
                ++heads;
                w = fw;
                sign = s;
                continue;
            }
            if (depends(f, z, zb)) { linear = false; break; }
            rest.push_back(p == 1 ? f : pow_si(f, p));
        }
        if (!linear || heads > 1) { linear = false; break; }
        lin_add(lin, heads ? w : Word{}, mul(number(ctx, coeff * Num(sign)), mul(ctx, rest)));
    }
    SVLin out;
    if (linear) out = lin_clean(lin);
    else out = reduce_form(to_form(expand(sv_expand_at(e1, z, zbar_of(z, zb))), z, zbar_of(z, zb)));
    if (g)
        for (auto& [v, c] : out)
            if (wsign(v) < 0) c = neg(c);
    return out;
}

Expr sv_reduce(const Expr& e, const Expr& z, const Expr& zb, const std::string& conv) {
    SVLin f = sv_coefficients(e, z, zb, "H");
    return sv_lin_expr(e.ctx(), f, z, conv);
}

bool sv_is_single_valued(const Expr& e, const Expr& z, const Expr& zb) {
    try {
        sv_coefficients(e, z, zb, "H");
        return true;
    } catch (const NotSingleValued&) {
        return false;
    }
}

// ---------------------------------------------------------------- maps

SVLin sv_transform_table(const SVWord& w, const std::string& kind, const std::string& conv) {
    bool g = conv_g(conv);
    for (int l : w)
        if (l != 0 && l != 1) throw UnsupportedDomainError("sv_transform: the letters are 0 and 1");
    std::lock_guard<std::recursive_mutex> lock(mu());
    std::string k = kind == "zb" || kind == "conjugate" ? "conj" : kind;
    SVLin t = table(k, w);
    if (g)
        for (auto& [v, c] : t)
            if (wsign(w) * wsign(v) < 0) c = neg(c);
    return t;
}

Expr sv_transform(const SVWord& w, const Expr& z, const std::string& kind, const std::string& conv) {
    SVLin t = sv_transform_table(w, kind, "H");
    return scale_lin_expr(z.ctx(), t, z, conv, conv_g(conv) ? wsign(w) : 1);
}

Expr sv_rewrite(const Expr& e, const Expr& z, const Expr& zb) {
    std::lock_guard<std::recursive_mutex> lock(mu());
    return map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        Expr x;
        SVWord w;
        long s;
        if (!sv_call(r, x, w, s) || x == z) return r;
        std::string kind;
        bool anti;
        if (!classify(x, z, zb, kind, anti)) return r;
        SVLin t = lin_of_map(w, kind, anti);
        return scale_lin_expr(r.ctx(), t, z, as<CallNode>(r).head->special == Special::SVMPL ? "G" : "H", s);
    });
}

// ---------------------------------------------------------------- values, expansions, derivatives

Expr sv_at_one(const SVWord& w, const std::string& conv, const std::string& basis) {
    bool g = conv_g(conv);
    for (int l : w)
        if (l != 0 && l != 1) throw UnsupportedDomainError("sv_at_one: the letters are 0 and 1");
    Expr v;
    {
        std::lock_guard<std::recursive_mutex> lock(mu());
        v = at_one_h(w);
    }
    if (g && wsign(w) < 0) v = neg(v);
    if (basis == "zetaSV") return to_zeta_sv(v);
    if (basis != "mzv") throw UnsupportedDomainError("sv_at_one: the basis is \"mzv\" or \"zetaSV\"");
    return v;
}

std::vector<std::tuple<int, SVWord, SVWord, Expr>> sv_expansion_at_zero(const SVWord& w, const std::string& conv) {
    long s = conv_g(conv) ? wsign(w) : 1;
    std::lock_guard<std::recursive_mutex> lock(mu());
    std::map<std::tuple<int, Word, Word>, Expr> acc;
    Context* ctx = C();
    for (auto& [u, v, c] : sv_expansion(w)) {
        const auto& tu = trail(u);
        const auto& tv = trail(v);
        for (auto& [ju, du] : tu)
            for (auto& [jv, dv] : tv) {
                if (jv.first != 0) continue;  // the log zb powers recombine with log z into L = log|z|^2
                auto key = std::make_tuple(ju.first, ju.second, jv.second);
                Expr term = mul(number(ctx, du * dv * Num(s)), c);
                auto it = acc.find(key);
                if (it == acc.end()) acc.emplace(key, term);
                else it->second = add(it->second, term);
            }
    }
    std::vector<std::tuple<int, SVWord, SVWord, Expr>> out;
    for (auto& [k, c] : acc) {
        Expr r = simp(c);
        if (!is_zero(r)) out.emplace_back(std::get<0>(k), std::get<1>(k), std::get<2>(k), r);
    }
    return out;
}

Expr sv_series(const SVWord& w, const Expr& z, const std::string& point, const Expr& L, const Expr& zb,
               const std::string& conv) {
    Context* ctx = z.ctx();
    long s = conv_g(conv) ? wsign(w) : 1;
    Expr zbe = zbar_of(z, zb), one = ctx->one();
    SVLin lin;
    Expr y, yb;
    if (point == "0") {
        lin[w] = one;
        y = z, yb = zbe;
    } else if (point == "1") {  // L_w(z) = L_w(1 - y), y = 1 - z
        lin = sv_transform_table(w, "1-z", "H");
        y = sub(one, z), yb = sub(one, zbe);
    } else if (point == "inf") {  // L_w(z) = L_w(1/y), y = 1/z
        lin = sv_transform_table(w, "1/z", "H");
        y = pow_si(z, -1), yb = pow_si(zbe, -1);
    } else {
        throw UnsupportedDomainError("sv_series: the point is \"0\", \"1\" or \"inf\"");
    }
    std::vector<Expr> parts;
    for (auto& [v, c] : lin)
        for (auto& [p, u, vb, d] : sv_expansion_at_zero(v, "H"))
            parts.push_back(mul(ctx, {c, d, pow_si(L, p), H(ctx, y, u), H(ctx, yb, vb)}));
    Expr r = add(ctx, parts);
    return expand(s == 1 ? r : neg(r));
}

Expr sv_diagonal(const SVWord& w, const Expr& n, const Expr& L, const std::string& conv) {
    Context* ctx = n.ctx();
    std::map<std::tuple<int, int, std::vector<int>>, Expr> acc;  // (p, power of 1/n, indices) -> c
    for (auto& [p, u, v, c] : sv_expansion_at_zero(w, conv)) {
        if (u.empty() || v.empty()) continue;  // n >= 1
        auto mu_ = m_notation(u), mv = m_notation(v);
        std::vector<int> a(mu_.begin() + 1, mu_.end()), b(mv.begin() + 1, mv.end());
        for (auto& [idx, m] : stuffle(a, b)) {
            auto key = std::make_tuple(p, mu_[0] + mv[0], idx);
            Expr term = mul(integer(ctx, m), c);
            auto it = acc.find(key);
            if (it == acc.end()) acc.emplace(key, term);
            else it->second = add(it->second, term);
        }
    }
    std::vector<Expr> parts;
    Expr nm1 = sub(n, ctx->one());
    for (auto& [k, c] : acc)
        parts.push_back(mul(ctx, {simp(c), pow_si(L, std::get<0>(k)), pow_si(n, -std::get<1>(k)),
                                  zsum_call(ctx, nm1, std::get<2>(k))}));
    return add(ctx, parts);
}

Expr sv_dz(const Expr& e, const Expr& z, const std::string& conv) {
    Context* ctx = e.ctx();
    SVLin f = sv_coefficients(e, z, Expr(), "H"), A, B;
    for (auto& [w, c] : f) {
        if (w.empty()) continue;
        lin_add(w[0] == 0 ? A : B, slice(w, 1, w.size()), c);
    }
    return add(div(sv_lin_expr(ctx, lin_clean(A), z, conv), z),
               div(sv_lin_expr(ctx, lin_clean(B), z, conv), sub(ctx->one(), z)));
}

Expr sv_dzbar(const Expr& e, const Expr& z, const std::string& conv) {
    Context* ctx = e.ctx();
    SVLin f = sv_coefficients(e, z, Expr(), "H"), A, B;
    std::lock_guard<std::recursive_mutex> lock(mu());
    // dL/dzb = L (x0/zb + y1/(1 - zb))
    for (auto& [w, c] : f) {
        if (w.empty()) continue;
        ensure(w.size());
        if (w.back() == 0) lin_add(A, slice(w, 0, w.size() - 1), c);
        for (size_t cut = 0; cut < w.size(); ++cut) {
            auto it = tab().y1.find(slice(w, cut, w.size()));
            if (it != tab().y1.end()) lin_add(B, slice(w, 0, cut), mul(c, it->second));
        }
    }
    Expr zbe = conj_of(z);
    return add(div(sv_lin_expr(ctx, lin_clean(A), z, conv), zbe),
               div(sv_lin_expr(ctx, lin_clean(B), z, conv), sub(ctx->one(), zbe)));
}

// ---------------------------------------------------------------- Koba-Nielsen integration by parts

namespace {

// int |z|^2 L ~ P L Q (kind "z"), int |1 - z|^2 L ~ P' L Q' (kind "1-z"):
//   z L ~ A^-1 (s + x0) L, (1 - z) L ~ A^-1 (t - x1) L, A = s + t + x0 - x1 (holomorphic parts);
//   zb L ~ L (s + x0) B^-1, (1 - zb) L ~ L (t - y1) B^-1, B = s + t + x0 - y1 (dL/dzb = L (x0/zb + y1/(1 - zb))).
SVLin kn_shift_lin(const SVLin& f, const Expr& s, const Expr& t, const std::string& kind) {
    WOLFSYMB_CITE("Brown2004svmpl");
    WOLFSYMB_CITE("DixonDuhrPennington2012");
    WOLFSYMB_CITE("SchlottererStieberger2013");
    WOLFSYMB_CITE("BrownDupont2021");
    WOLFSYMB_CITE("VanhoveZerbini2018");
    Context* ctx = s.ctx();
    if (kind != "z" && kind != "1-z") throw UnsupportedDomainError("kn_shift: the kind is \"z\" or \"1-z\"");
    bool zk = kind == "z";
    size_t N = 0;
    for (auto& [w, c] : f) N = std::max(N, w.size());
    std::lock_guard<std::recursive_mutex> lock(mu());
    if (N) ensure(N);
    Expr sig = add(s, t);
    auto ainv = [&](const Word& a) {
        long sg = (a.size() + sv_ones(a)) % 2 ? -1 : 1;
        return mul(integer(ctx, sg), pow_si(sig, -(long)a.size() - 1));
    };
    auto P = [&](const Word& a) {
        Expr r = mul(zk ? s : t, ainv(a));
        if (!a.empty() && a.back() == (zk ? 0 : 1)) {
            Expr x = ainv(slice(a, 0, a.size() - 1));
            r = zk ? add(r, x) : sub(r, x);
        }
        return r;
    };
    // B^-1 = sum_k (-1)^k sig^(-k-1) D^k, D = x0 - y1
    NSer D{{Word{0}, ctx->one()}};
    for (auto& [w, c] : tab().y1)
        if (w.size() <= N) nadd(D, w, neg(c));
    clean(D, false);
    NSer Binv{{Word{}, pow_si(sig, -1)}}, Dk{{Word{}, ctx->one()}};
    for (size_t k = 1; k <= N; ++k) {
        Dk = nmul(Dk, D, N);
        if (Dk.empty()) break;
        Expr fk = mul(integer(ctx, k % 2 ? -1 : 1), pow_si(sig, -(long)k - 1));
        for (auto& [w, c] : Dk) nadd(Binv, w, mul(fk, c));
    }
    NSer Q;
    if (zk) {
        for (auto& [w, c] : Binv) {
            nadd(Q, w, mul(s, c));
            nadd(Q, cat(Word{0}, w), c);
        }
    } else {
        for (auto& [w, c] : Binv) nadd(Q, w, mul(t, c));
        NSer y1;
        for (auto& [w, c] : tab().y1)
            if (w.size() <= N) y1.emplace(w, c);
        for (auto& [w, c] : nmul(y1, Binv, N)) nadd(Q, w, neg(c));
    }
    SVLin out;
    for (auto& [w, fw] : f) {
        check_deadline();
        for (size_t i = 0; i <= w.size(); ++i)
            for (size_t j = i; j <= w.size(); ++j) {
                auto q = Q.find(slice(w, j, w.size()));
                if (q == Q.end()) continue;
                lin_add(out, slice(w, i, j), mul(ctx, {fw, P(slice(w, 0, i)), q->second}));
            }
    }
    return lin_clean(out);
}

}  // namespace

Expr kn_shift(const Expr& f, const Expr& z, const Expr& s, const Expr& t, const std::string& kind,
              const std::string& conv) {
    SVLin a = sv_coefficients(f, z, Expr(), "H");
    return sv_lin_expr(f.ctx(), kn_shift_lin(a, s, t, kind), z, conv);
}

Expr kn_crossing(const Expr& f, const Expr& z, const Expr& s, const Expr& t, const std::string& kind,
                 const std::string& conv) {
    Context* ctx = f.ctx();
    Expr u = neg(add(s, t));
    auto subs = [&](const ExprMap<Expr>& m) { return substitute(f, m); };
    SVLin out;
    if (kind == "st") {
        SVLin a = sv_coefficients(subs({{s, t}, {t, s}}), z, Expr(), "H");
        std::lock_guard<std::recursive_mutex> lock(mu());
        out = compose(a, "1-z");
    } else if (kind == "su") {
        SVLin a = sv_coefficients(subs({{s, u}}), z, Expr(), "H");
        SVLin b;
        {
            std::lock_guard<std::recursive_mutex> lock(mu());
            b = compose(a, "1/z");
        }
        out = kn_shift_lin(b, s, t, "z");
    } else if (kind == "tu") {
        SVLin a = sv_coefficients(subs({{t, u}}), z, Expr(), "H");
        SVLin b;
        {
            std::lock_guard<std::recursive_mutex> lock(mu());
            b = compose(a, "z/(z-1)");
        }
        out = kn_shift_lin(b, s, t, "1-z");
    } else {
        throw UnsupportedDomainError("kn_crossing: the kind is \"st\", \"su\" or \"tu\"");
    }
    return sv_lin_expr(ctx, out, z, conv);
}

Expr kn_symmetrize(const Expr& f, const Expr& z, const std::string& conv) {
    Context* ctx = f.ctx();
    SVLin a = sv_coefficients(f, z, Expr(), "H"), out;
    std::lock_guard<std::recursive_mutex> lock(mu());
    SVLin b = compose(a, "conj");
    Expr half = number(ctx, Num(1, 2));
    for (auto& [w, c] : a) lin_add(out, w, mul(half, c));
    for (auto& [w, c] : b) lin_add(out, w, mul(half, c));
    return sv_lin_expr(ctx, lin_clean(out), z, conv);
}

// ---------------------------------------------------------------- nested sums

Expr zsum_call(Context* ctx, const Expr& n, const std::vector<int>& b) {
    WOLFSYMB_CITE("MochUwerWeinzierl2002");
    std::vector<Expr> a{n};
    for (int x : b) a.push_back(integer(ctx, x));
    return call(ctx->function("zSum", -1), a, ctx);
}

Expr hpl_coefficient(const SVWord& w, const Expr& n) {
    Context* ctx = n.ctx();
    if (w.empty()) throw UnsupportedDomainError("hpl_coefficient: the word is empty (H = 1)");
    for (int l : w)
        if (l != 0 && l != 1) throw UnsupportedDomainError("hpl_coefficient: the letters are 0 and 1");
    auto m = m_notation(w);
    return mul(pow_si(n, -m[0]), zsum_call(ctx, sub(n, ctx->one()), std::vector<int>(m.begin() + 1, m.end())));
}

Expr zsum_generating(const std::vector<int>& b, const Expr& x) {
    Context* ctx = x.ctx();
    return div(H(ctx, x, word_of_m(b)), sub(ctx->one(), x));
}

Expr zsum_stuffle(const Expr& e) {
    WOLFSYMB_CITE("Hoffman2000");
    Context* ctx = e.ctx();
    return map_bottom_up(e, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        if (r.kind() != Kind::Mul && r.kind() != Kind::Pow) return r;
        Num coeff(1);
        std::vector<std::pair<Expr, std::vector<std::vector<int>>>> groups;
        std::vector<Expr> rest;
        for (auto& [f, p] : factors_of(r, coeff)) {
            std::vector<int> b;
            bool z = f.kind() == Kind::Call && as<CallNode>(f).head->special == Special::ZSum &&
                     polylog_indices(as<CallNode>(f).args, 1, b);
            if (!z) {
                rest.push_back(p == 1 ? f : pow_si(f, p));
                continue;
            }
            const Expr& m = as<CallNode>(f).args[0];
            size_t g = 0;
            while (g < groups.size() && !(groups[g].first == m)) ++g;
            if (g == groups.size()) groups.push_back({m, {}});
            for (long i = 0; i < p; ++i) groups[g].second.push_back(b);
        }
        bool any = false;
        for (auto& g : groups) any = any || g.second.size() >= 2;
        if (!any) return r;
        std::vector<Expr> parts{number(ctx, coeff)};
        for (auto& x : rest) parts.push_back(x);
        for (auto& [m, bs] : groups) {
            std::map<std::vector<int>, long> lin{{{}, 1}};
            for (auto& b : bs) {
                std::map<std::vector<int>, long> next;
                for (auto& [a, k] : lin)
                    for (auto& [c, k2] : stuffle(a, b)) next[c] += k * k2;
                lin = std::move(next);
            }
            std::vector<Expr> sum;
            for (auto& [c, k] : lin) sum.push_back(mul(integer(ctx, k), zsum_call(ctx, m, c)));
            parts.push_back(add(ctx, sum));
        }
        return expand(mul(ctx, parts));
    });
}

// ---------------------------------------------------------------- regularised zeta(n + 2 eps, b)

namespace {

constexpr int NE = 16;  // highest eps order kept in intermediate series

struct LS {  // Laurent series sum_k c_k eps^k, known through eps^prec
    std::map<int, Expr> c;
    int prec = NE;
    LS() = default;
    LS(std::map<int, Expr> m, int p = NE) : prec(p) {
        for (auto& [k, v] : m)
            if (k <= p && !is_zero(v)) c.emplace(k, v);
    }
    int low() const { return c.empty() ? prec + 1 : c.begin()->first; }
};

LS ls_const(const Expr& v) { return LS({{0, v}}); }

LS operator+(const LS& a, const LS& b) {
    std::map<int, Expr> r = a.c;
    for (auto& [k, v] : b.c) {
        auto it = r.find(k);
        if (it == r.end()) r.emplace(k, v);
        else it->second = expand(add(it->second, v));
    }
    return LS(r, std::min(a.prec, b.prec));
}

LS operator*(const LS& a, const LS& b) {
    int p = std::min({a.prec + b.low(), b.prec + a.low(), NE});
    std::map<int, Expr> r;
    for (auto& [k1, v1] : a.c)
        for (auto& [k2, v2] : b.c) {
            int k = k1 + k2;
            if (k > p) continue;
            Expr t = mul(v1, v2);
            auto it = r.find(k);
            if (it == r.end()) r.emplace(k, t);
            else it->second = add(it->second, t);
        }
    for (auto& [k, v] : r) v = expand(v);
    return LS(r, p);
}

LS scale(const LS& a, const Expr& x) {
    std::map<int, Expr> r;
    for (auto& [k, v] : a.c) r.emplace(k, expand(mul(v, x)));
    return LS(r, a.prec);
}

LS trunc(const LS& a, int p) { return LS(a.c, std::min(p, a.prec)); }

Num bernoulli(int n) {
    static auto& B = *new std::vector<Num>{Num(1)};
    while ((int)B.size() <= n) {
        int m = (int)B.size();
        Num s(0), binom(1);  // binom(m + 1, j)
        for (int j = 0; j < m; ++j) {
            s += binom * B[j];
            binom = binom * Num(m + 1 - j) / Num(j + 1);
        }
        B.push_back(-s / Num(m + 1));
    }
    return B[n];
}

Num fact_num(int n) {
    Num f(1);
    for (int i = 2; i <= n; ++i) f *= Num(i);
    return f;
}

Num binom_num(int n, int k) {
    if (k < 0 || k > n) return Num(0);
    return fact_num(n) / (fact_num(k) * fact_num(n - k));
}

struct ZR {
    Context* ctx;
    std::map<std::pair<int, std::vector<int>>, LS> zmemo, fmemo, rmemo;
    LS lg1, g1, rg1;
    explicit ZR(Context* c) : ctx(c) {
        std::map<int, Expr> m;
        m[1] = mul(integer(ctx, -2), constant(ctx, ConstantId::EulerGamma));
        for (int k = 2; k <= NE; ++k)
            m[k] = mul(number(ctx, Num(k % 2 ? -1 : 1) * Num(2).pow_si(k) / Num(k)),
                       call(ctx->builtin(Builtin::Zeta), {integer(ctx, k)}, ctx));
        lg1 = LS(m);
        g1 = exp_series(lg1);
        rg1 = exp_series(scale(lg1, integer(ctx, -1)));
    }
    LS exp_series(const LS& a) {
        LS r = ls_const(ctx->one()), term = ls_const(ctx->one());
        for (int n = 1; n <= NE; ++n) {
            term = scale(term * a, number(ctx, Num(1) / Num(n)));
            if (term.c.empty()) break;
            r = r + term;
        }
        return r;
    }
    LS lin(int a) {  // a + 2 eps
        std::map<int, Expr> m{{1, integer(ctx, 2)}};
        if (a) m[0] = integer(ctx, a);
        return LS(m);
    }
    LS inv_lin(int a) {  // 1/(a + 2 eps)
        if (a == 0) return LS({{-1, number(ctx, Num(1, 2))}});
        std::map<int, Expr> m;
        for (int k = 0; k <= NE; ++k) m[k] = number(ctx, Num(-2).pow_si(k) / Num(a).pow_si(k + 1));
        return LS(m);
    }
    LS gam(int m) {  // Gamma(m + 2 eps)
        LS r = g1;
        if (m >= 1)
            for (int j = 1; j < m; ++j) r = r * lin(j);
        else
            for (int j = m; j < 1; ++j) r = r * inv_lin(j);
        return r;
    }
    LS rgam(int m) {  // 1/Gamma(m + 2 eps)
        LS r = rg1;
        if (m >= 1)
            for (int j = 1; j < m; ++j) r = r * inv_lin(j);
        else
            for (int j = m; j < 1; ++j) r = r * lin(j);
        return r;
    }
    Expr riemann_nonpos(int m) {
        if (m == 0) return number(ctx, Num(-1, 2));
        return number(ctx, -bernoulli(1 - m) / Num(1 - m));
    }
    Expr mzv(const std::vector<int>& idx) {  // convergent or shuffle-regularised zeta(idx)
        if (idx.empty()) return ctx->one();
        return zeta_word(word_of_m(idx));
    }
    LS zreg(int n, const std::vector<int>& b) {
        auto key = std::make_pair(n, b);
        auto it = zmemo.find(key);
        if (it != zmemo.end()) return it->second;
        LS r;
        if (n >= 2) {
            std::vector<int> idx{n};
            idx.insert(idx.end(), b.begin(), b.end());
            r = LS({{0, mzv(idx)}}, 0);
        } else if (n == 1) {
            size_t l = 0;
            while (l < b.size() && b[l] == 1) ++l;
            std::vector<int> bp(b.begin() + (long)l, b.end());
            r = LS({}, 0);
            for (size_t i = 0; i <= l + 1; ++i) {
                std::vector<int> rest(l + 1 - i, 1);
                rest.insert(rest.end(), bp.begin(), bp.end());
                Expr zr = mzv(rest);
                if (is_zero(zr)) continue;
                LS Y = i == 0 ? ls_const(ctx->one())
                              : rg1 * LS({{-(int)i, number(ctx, Num(1) / Num(2).pow_si((long)i))}});
                r = r + scale(trunc(Y, 0), zr);
            }
            r = trunc(r, 0);
        } else if (b.empty()) {
            r = LS({{0, riemann_nonpos(n)}}, 0);
        } else {
            r = trunc(frec(n, b) * rgam(n), 0);
        }
        return zmemo.emplace(key, r).first->second;
    }
    LS fgen(int m, const std::vector<int>& w) {  // Gamma(m + 2 eps) zeta(m + 2 eps, w)
        if (m >= 1) return gam(m) * zreg(m, w);
        if (w.empty()) return gam(m) * LS({{0, riemann_nonpos(m)}}, 0);
        return frec(m, w);
    }
    LS frec(int n1, const std::vector<int>& w) {  // singular part of F(n1 + 2 eps, w), n1 <= 0 (D.12)
        auto key = std::make_pair(n1, w);
        auto it = rmemo.find(key);
        if (it != rmemo.end()) return it->second;
        check_deadline();
        int w1 = w[0];
        std::vector<int> wr(w.begin() + 1, w.end());
        int kmax = std::max(1 - n1, 2 - n1 - w1) + 1;
        LS r({}, -1);
        for (int k = 0; k <= kmax; ++k) {
            Num Bk = k == 1 ? Num(-1, 2) : bernoulli(k);
            if (Bk.is_zero()) continue;
            LS inner = fgen(n1 + w1 + k - 1, wr);
            for (int i = 0; i < w1; ++i) {
                Num c = Bk / fact_num(k) / fact_num(w1 - 1) * binom_num(w1 - 1, i) * Num(i % 2 ? -1 : 1);
                r = r + scale(inv_lin(n1 + i + k - 1) * inner, number(ctx, c));
            }
        }
        r = trunc(r, -1);
        return rmemo.emplace(key, r).first->second;
    }
};

}  // namespace

Expr zeta_reg(int n, const std::vector<int>& b, const Expr& eps) {
    WOLFSYMB_CITE("JacksonRenWangWen2026");
    Context* ctx = eps.ctx();
    for (int x : b)
        if (x < 1) throw UnsupportedDomainError("zeta_reg: the indices b must be positive integers");
    if (n >= 2) {
        std::vector<int> idx{n};
        idx.insert(idx.end(), b.begin(), b.end());
        return ZR(ctx).mzv(idx);
    }
    std::lock_guard<std::recursive_mutex> lock(mu());
    static auto& zr = *new ZR(C());
    LS r = zr.zreg(n, b);
    std::vector<Expr> parts;
    for (auto& [k, c] : r.c)
        if (k <= 0) parts.push_back(mul(zeta_reduce(c), pow_si(eps, k)));
    return add(ctx, parts);
}

// ---------------------------------------------------------------- numerics

void svhpl_acb(acb_t out, const SVWord& w, long sign, const acb_t z, slong prec) {
    std::vector<std::tuple<Word, Word, Expr>> terms = sv_expansion(w);
    std::map<Word, size_t> idx;
    std::vector<Word> words;
    for (auto& [u, v, c] : terms)
        for (const Word* x : {&u, &v})
            if (!x->empty() && !idx.count(*x)) {
                idx.emplace(*x, words.size());
                words.push_back(*x);
            }
    acb_ptr vals = _acb_vec_init((slong)std::max<size_t>(words.size(), 1));
    acb_t t, c;
    acb_init(t);
    acb_init(c);
    try {
        if (!words.empty()) polylog::hpl_batch(vals, words, z, prec, 1);
        acb_zero(out);
        for (auto& [u, v, k] : terms) {
            evaluate_acb_at(k, c, prec);
            if (!u.empty()) acb_mul(c, c, vals + idx.at(u), prec);
            if (!v.empty()) {
                acb_conj(t, vals + idx.at(v));  // H(v; zb) = conj H(v; z), read on the cut as z + i0
                acb_mul(c, c, t, prec);
            }
            acb_add(out, out, c, prec);
        }
        if (sign < 0) acb_neg(out, out);
    } catch (...) {
        _acb_vec_clear(vals, (slong)std::max<size_t>(words.size(), 1));
        acb_clear(t);
        acb_clear(c);
        throw;
    }
    _acb_vec_clear(vals, (slong)std::max<size_t>(words.size(), 1));
    acb_clear(t);
    acb_clear(c);
}

// ---------------------------------------------------------------- head rules

namespace {

Expr sv_l0(Context* ctx, const Head* head, const std::vector<Expr>& args) {
    if (head->special == Special::ZSum) {
        if (args.size() == 1) return ctx->one();
        std::vector<int> b;
        if (!polylog_indices(args, 1, b) || !is_integer_number(args[0]) || !num_of(args[0]).fits_si()) return Expr();
        long n = num_of(args[0]).get_si();
        if (n <= 0) return ctx->zero();
        if (n > 2000) return Expr();
        // S_j(m) = S_j(m - 1) + m^-b_j S_{j+1}(m - 1), S_{k+1} = 1
        std::vector<Num> next(n + 1, Num(1));
        for (size_t j = b.size(); j-- > 0;) {
            std::vector<Num> cur(n + 1, Num(0));
            for (long m = 1; m <= n; ++m) cur[m] = cur[m - 1] + Num(m).pow_si(-b[j]) * next[m - 1];
            next = std::move(cur);
        }
        return number(ctx, next[n]);
    }
    if (args.size() == 1) return ctx->one();
    std::vector<int> a;
    if (!polylog_indices(args, 1, a)) return Expr();
    const Expr& z = args[0];
    for (int l : a)
        if (l != 0 && l != 1) {
            if (head->special == Special::SVMPL) return is_zero(z) ? ctx->zero() : Expr();  // general letters: svgpl.cpp
            throw UnsupportedDomainError(head->name + ": the letters are 0 and 1");
        }
    if (is_zero(z) && sv_ones(a) > 0) return ctx->zero();
    if (is_number(z) && num_of(z).is_one() && a[0] != 1)
        return sv_at_one(a, head->special == Special::SVMPL ? "G" : "H");
    return Expr();
}

Expr sv_partial(const CallNode& c, size_t k, Context* ctx) {
    if (c.head->special == Special::ZSum) {
        if (k != 0) throw UnsupportedDomainError("diff: the indices of zSum are constants");
        return zsum_partial(c, ctx);
    }
    if (k != 0) throw UnsupportedDomainError("diff: the letters of " + c.head->name + " are constants");
    const Expr& x = c.args[0];
    if (x.kind() != Kind::Symbol)
        throw UnsupportedDomainError("diff: " + c.head->name + "(z, ...) is not holomorphic; it is differentiated only in a "
                                     "symbol z (use sv_dz and sv_dzbar for Wirtinger derivatives)");
    std::vector<Expr> args(c.args.begin(), c.args.end());
    Expr self = call(c.head, args, ctx);
    std::string conv = c.head->special == Special::SVMPL ? "G" : "H";
    Expr z0;
    Word w;
    long sign;
    if (!sv_call(self, z0, w, sign)) return add(svg_dz(self, x), mul(svg_dzbar(self, x), diff(conj_of(x), x)));
    return add(sv_dz(self, x, conv), mul(sv_dzbar(self, x, conv), diff(conj_of(x), x)));
}

}  // namespace

void register_svhpl_head_traits() {
    HeadTraits t;
    t.l0 = sv_l0;
    t.partial = sv_partial;
    register_head_traits(Special::SVHPL, t);
    register_head_traits(Special::SVMPL, t);
    register_head_traits(Special::ZSum, t);
}

}  // namespace wolfsymb
