// The transcendental Risch algorithm and Risch-Norman on the kernel: see risch.hpp. A port of
// python/wolfsymb/risch.py (the reference); each function names its Python original and keeps its order of
// kernel operations, so that both give the same expressions.
#include "integrate/risch.hpp"

#include <algorithm>
#include <chrono>
#include <deque>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <unordered_map>

#include <flint/fmpz.h>
#include <flint/fmpq.h>

#include "core/error.hpp"
#include "expr/ops.hpp"
#include "integrate/rational.hpp"
#include "io/lower.hpp"
#include "linear/solve.hpp"
#include "poly/poly.hpp"
#include "tools/tools.hpp"

namespace wolfsymb::risch {
namespace {

using std::optional;
using std::pair;
using std::string;
using std::vector;
using SteadyClock = std::chrono::steady_clock;

// ---------------------------------------------------------------- control flow (the Python exceptions)

struct Undecided { string msg; };
struct NonElem { string msg; };
struct Unsupported { string msg; };
struct Inexpressible { string msg; };
struct CosOdd {};
struct Seed {
    Expr w;
    long L = 1;
    bool tan = false;
};
struct Rebase { Seed seed; };

// ---------------------------------------------------------------- the context of one call

struct PairHash {
    size_t operator()(const pair<Expr, Expr>& p) const {
        return std::hash<const void*>()(p.first.get()) * 31 + std::hash<const void*>()(p.second.get());
    }
};

// Symbol tables of a context (interned once; the kernel keeps symbols alive anyway).
struct Tables {
    vector<Expr> ksyms, cexp, bcs, aux, katoms, usyms, asyms, bsyms;
    Expr isym, Zs;
};

struct Env {
    Context* c = nullptr;
    string projection = "surface";
    SteadyClock::time_point deadline;
    Expr zero, one, I, Zs, half;
    const Tables* tb = nullptr;
    Expr isym;
    // Memos of pure kernel functions for the duration of one call (hash-consed inputs: same input, same
    // output, so the results are those of the uncached calls).
    ExprMap<Expr> tg;
    ExprMap<vector<Expr>> fs;
    ExprMap<pair<Expr, Expr>> fr;
    std::unordered_map<pair<Expr, Expr>, std::map<long, Expr>, PairHash> lau;
};
thread_local Env* E = nullptr;

Expr sym(const string& name) { return symbol(E->c, name); }
vector<Expr> symtab(const char* prefix, int n) {
    vector<Expr> v;
    v.reserve(n);
    for (int i = 0; i < n; ++i) v.push_back(sym(string(prefix) + std::to_string(i)));
    return v;
}

struct EnvScope {
    Env env;
    Env* saved;
    EnvScope(Context* c, double seconds, const string& projection) {
        saved = E;
        E = &env;
        env.c = c;
        env.projection = projection;
        env.deadline = SteadyClock::now() + std::chrono::duration_cast<SteadyClock::duration>(
                                                std::chrono::duration<double>(seconds));
        env.zero = c->zero();
        env.one = c->one();
        env.half = c->half();
        env.I = imaginary_unit(c);
        const Tables& tb = tables(c);
        env.Zs = tb.Zs;
        env.isym = tb.isym;
        env.tb = &tb;
    }
    static const Tables& tables(Context* c) {
        static std::mutex mu;
        static std::unordered_map<Context*, std::unique_ptr<Tables>> all;
        std::lock_guard<std::mutex> lock(mu);
        auto& slot = all[c];
        if (!slot) {
            slot = std::make_unique<Tables>();
            slot->Zs = sym("wsRischZ");
            slot->isym = sym("wsRischImag");
            slot->ksyms = symtab("wsRischT", 64);
            slot->cexp = symtab("wsRischE", 16);
            slot->bcs = symtab("wsRischBC", 16);
            slot->aux = symtab("wsRischC", 16);
            slot->katoms = symtab("wsRischK", 64);
            slot->usyms = symtab("wsRischU", 400);
            slot->asyms = symtab("wsRischA", 1500);
            slot->bsyms = symtab("wsRischB", 200);
        }
        return *slot;
    }
    ~EnvScope() { E = saved; }
};

bool past_deadline() { return SteadyClock::now() > E->deadline; }

// ---------------------------------------------------------------- expression helpers

const Expr& ZERO() { return E->zero; }
const Expr& ONE() { return E->one; }
Expr N(long v) { return integer(E->c, v); }
Expr numx(const Num& v) { return number(E->c, v); }
Expr P(const Expr& a, long n) { return pow(a, integer(E->c, n)); }
Expr tg(const Expr& e) {
    auto it = E->tg.find(e);
    if (it != E->tg.end()) return it->second;
    Expr r = together(e);
    E->tg.emplace(e, r);
    E->tg.emplace(r, r);   // together is idempotent on its own output
    return r;
}
const vector<Expr>& fsyms(const Expr& e) {
    auto it = E->fs.find(e);
    if (it != E->fs.end()) return it->second;
    return E->fs.emplace(e, free_symbols(e)).first->second;
}
pair<Expr, Expr> frac(const Expr& e) {
    auto it = E->fr.find(e);
    if (it != E->fr.end()) return it->second;
    pair<Expr, Expr> r = fraction(e);
    E->fr.emplace(e, r);
    return r;
}
Expr addv(const vector<Expr>& v) { return add(E->c, v); }
Expr fexp(const Expr& u) { return call(E->c->builtin(Builtin::Exp), {u}, E->c); }
Expr flog(const Expr& u) { return call(E->c->builtin(Builtin::Log), {u}, E->c); }
Expr fatan(const Expr& u) { return call(E->c->builtin(Builtin::ATan), {u}, E->c); }
Expr ftan(const Expr& u) { return call(E->c->builtin(Builtin::Tan), {u}, E->c); }
Expr fsin(const Expr& u) { return call(E->c->builtin(Builtin::Sin), {u}, E->c); }
Expr fcos(const Expr& u) { return call(E->c->builtin(Builtin::Cos), {u}, E->c); }
Expr fsqrt(const Expr& u) { return pow(u, E->half); }
Expr fcall(Builtin b, const vector<Expr>& args) { return call(E->c->builtin(b), args, E->c); }
string str(const Expr& e) { return print_text(e, E->projection); }

ExprSet fs(const Expr& e) {
    vector<Expr> v = fsyms(e);
    return ExprSet(v.begin(), v.end());
}
bool infs(const Expr& e, const Expr& s) {
    for (const Expr& v : fsyms(e))
        if (v == s) return true;
    return false;
}
bool has_free(const Expr& e) { return !fsyms(e).empty(); }

bool has_i(const Expr& e) {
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

// _num_value: a real rational number.
optional<Num> numv(const Expr& e) {
    if (e.kind() != Kind::Number || !num_of(e).is_real()) return std::nullopt;
    return num_of(e);
}
int nsgn(const Num& v) { return fmpq_sgn(v.re()); }
bool nint(const Num& v) { return v.is_integer(); }
long nget(const Num& v) { return fmpz_get_si(fmpq_numref(v.re())); }
long nden(const Num& v) { return fmpz_get_si(fmpq_denref(v.re())); }

bool is_call(const Expr& e, Builtin b) { return e.kind() == Kind::Call && as<CallNode>(e).head->builtin == b; }
vector<Expr> argsv(const Expr& e) { return args_view(e); }

// _nodes: depth-first, last argument first, each node once.
vector<Expr> nodes(const Expr& e) {
    vector<Expr> out, stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr n = stack.back();
        stack.pop_back();
        if (seen.count(n)) continue;
        seen.insert(n);
        out.push_back(n);
        for (const Expr& a : argsv(n)) stack.push_back(a);
    }
    return out;
}

// _rebuild
Expr rebuild_like(const Expr& e, const vector<Expr>& args) {
    if (e.kind() == Kind::Add) return addv(args);
    if (e.kind() == Kind::Mul) {
        Expr r = ONE();
        for (const Expr& a : args) r = mul(r, a);
        return r;
    }
    return from_args(e, args);
}

// _conj
Expr conj_rec(const Expr& e, ExprMap<Expr>& memo) {
    auto it = memo.find(e);
    if (it != memo.end()) return it->second;
    Expr r;
    if (e.kind() == Kind::Number) {
        r = num_of(e).is_real() ? e : numx(num_of(e).conj());
    } else if (e.kind() == Kind::Constant || e.kind() == Kind::Symbol || argsv(e).empty()) {
        r = e;
    } else {
        vector<Expr> nw;
        for (const Expr& a : argsv(e)) nw.push_back(conj_rec(a, memo));
        r = from_args(e, nw);   // Python rebuilds always (fresh wrappers are never identical)
    }
    memo.emplace(e, r);
    return r;
}
Expr conj(const Expr& e) {
    ExprMap<Expr> memo;
    return conj_rec(e, memo);
}

// _split_ri
pair<Expr, Expr> split_ri(const Expr& e) {
    Expr c = conj(e);
    return {tg(div(add(e, c), N(2))), tg(div(sub(e, c), mul(N(2), E->I)))};
}

using Facs = vector<pair<Expr, long>>;

// _factor_list
pair<Expr, Facs> factor_list(const Expr& e0, bool gaussian = false) {
    Expr e = tg(e0);
    Expr f = e.kind() != Kind::Number ? factor(e, gaussian) : e;
    Expr cst = ONE();
    Facs out;
    vector<Expr> items = f.kind() == Kind::Mul ? argsv(f) : vector<Expr>{f};
    for (const Expr& a : items) {
        if (a.kind() == Kind::Number || (!has_free(a) && a.kind() != Kind::Pow)) {
            cst = mul(cst, a);
        } else if (a.kind() == Kind::Pow) {
            const auto& pw = as<PowNode>(a);
            auto q = numv(pw.exp);
            if (pw.exp.kind() == Kind::Number && q && nint(*q)) {
                if (has_free(pw.base)) out.push_back({pw.base, nget(*q)});
                else cst = mul(cst, a);
            } else if (has_free(a)) {
                out.push_back({a, 1});
            } else {
                cst = mul(cst, a);
            }
        } else {
            if (has_free(a)) out.push_back({a, 1});
            else cst = mul(cst, a);
        }
    }
    return {cst, out};
}

// ---------------------------------------------------------------- polynomials in a main variable t

using Laurent = std::map<long, Expr>;

Laurent laurent_(const Expr& p0, const Expr& t);
Laurent laurent(const Expr& p0, const Expr& t) {
    pair<Expr, Expr> key{p0, t};
    auto it = E->lau.find(key);
    if (it != E->lau.end()) return it->second;
    Laurent r = laurent_(p0, t);
    E->lau.emplace(key, r);
    return r;
}
Laurent laurent_(const Expr& p0, const Expr& t) {
    Expr p = tg(p0);
    if (p == ZERO()) return {};
    if (!infs(p, t)) return {{0, p}};
    auto [Nm, Dn] = frac(p);
    long m = 0;
    Expr Dr;
    if (infs(Dn, t)) {
        auto dc = coefficients(Dn, {t});
        if (dc.size() != 1) throw PyValueError("not a Laurent polynomial");
        m = dc[0].first[0];
        Dr = dc[0].second;
    } else {
        Dr = Dn;
    }
    Laurent out;
    for (auto& [k, v0] : coefficients(Nm, {t})) {
        Expr v = tg(div(v0, Dr));
        if (v != ZERO()) out[k[0] - m] = v;
    }
    return out;
}

long lmax(const Laurent& d) {
    if (d.empty()) throw PyValueError("max() iterable argument is empty");
    return d.rbegin()->first;
}

Expr lget(const Laurent& d, long k) {
    auto it = d.find(k);
    return it == d.end() ? ZERO() : it->second;
}

vector<Expr> cl(const Expr& p, const Expr& t) {
    Laurent d = laurent(p, t);
    if (d.empty()) return {};
    if (d.begin()->first < 0) throw PyValueError("not a polynomial");
    vector<Expr> out;
    for (long k = 0; k <= d.rbegin()->first; ++k) out.push_back(lget(d, k));
    return out;
}

Expr fromcl(const vector<Expr>& cs, const Expr& t) {
    vector<Expr> terms;
    for (size_t k = 0; k < cs.size(); ++k)
        if (cs[k] != ZERO()) terms.push_back(mul(cs[k], P(t, (long)k)));
    return terms.empty() ? ZERO() : tg(addv(terms));
}

long deg(const Expr& p, const Expr& t) {
    Laurent d = laurent(p, t);
    return d.empty() ? -1 : d.rbegin()->first;
}
long ord(const Expr& p, const Expr& t) {
    Laurent d = laurent(p, t);
    return d.empty() ? 1000000000L : d.begin()->first;
}
Expr lc(const Expr& p, const Expr& t) {
    Laurent d = laurent(p, t);
    return d.empty() ? ZERO() : d.rbegin()->second;
}

pair<Expr, Expr> pdivmod(const Expr& a, const Expr& b, const Expr& t) {
    vector<Expr> ca = cl(a, t), cb = cl(b, t);
    if (cb.empty()) throw PyZeroDivisionError("polynomial division by zero");
    size_t db = cb.size() - 1;
    Expr lb = cb.back();
    if (ca.size() <= db) return {ZERO(), tg(a)};
    vector<Expr> q(ca.size() - db, ZERO());
    for (long k = (long)ca.size() - 1; k >= (long)db; --k) {
        if (ca[k] == ZERO()) continue;
        Expr c = tg(div(ca[k], lb));
        q[k - db] = c;
        for (size_t j = 0; j <= db; ++j) ca[k - db + j] = tg(sub(ca[k - db + j], mul(c, cb[j])));
    }
    ca.resize(db);
    return {fromcl(q, t), fromcl(ca, t)};
}
Expr prem(const Expr& a, const Expr& b, const Expr& t) { return pdivmod(a, b, t).second; }
Expr quo(const Expr& a, const Expr& b) { return tg(div(a, b)); }

Expr monic(const Expr& p0, const Expr& t) {
    Expr p = tg(p0);
    if (p == ZERO()) return p;
    if (deg(p, t) <= 0) return ONE();
    return tg(div(p, lc(p, t)));
}

Expr pgcd(const Expr& a0, const Expr& b0, const Expr& t) {
    Expr a = tg(a0), b = tg(b0);
    if (a == ZERO()) return monic(b, t);
    if (b == ZERO()) return monic(a, t);
    if (deg(a, t) <= 0 || deg(b, t) <= 0) return ONE();
    Expr g = gcd_poly(frac(a).first, frac(b).first);
    return monic(g, t);
}

// _xgcd: (s, g) with s a = g (mod b)
pair<Expr, Expr> xgcd(const Expr& a, const Expr& b, const Expr& t) {
    Expr r0 = tg(a), r1 = tg(b), s0 = ONE(), s1 = ZERO();
    while (r1 != ZERO()) {
        auto [q, r] = pdivmod(r0, r1, t);
        r0 = r1;
        r1 = r;
        Expr s2 = tg(sub(s0, mul(q, s1)));
        s0 = s1;
        s1 = s2;
    }
    Expr l = lc(r0, t);
    return {tg(div(s0, l)), tg(div(r0, l))};
}

optional<pair<Expr, Expr>> ext_euclid(const Expr& a, const Expr& b, const Expr& c0, const Expr& t) {
    Expr c = tg(c0);
    if (c == ZERO()) return pair<Expr, Expr>{ZERO(), ZERO()};
    if (deg(b, t) <= 0) return pair<Expr, Expr>{ZERO(), tg(div(c, b))};
    auto [s0, g] = xgcd(a, b, t);
    auto [q, r] = pdivmod(c, g, t);
    if (r != ZERO()) return std::nullopt;
    Expr s = prem(tg(mul(s0, q)), b, t);
    auto [u, r2] = pdivmod(tg(sub(c, mul(s, a))), b, t);
    if (r2 != ZERO()) return std::nullopt;
    return pair<Expr, Expr>{s, u};
}

vector<Expr> sqf(const Expr& p0, const Expr& t) {
    Expr p = monic(p0, t);
    if (deg(p, t) <= 0) return {};
    Expr dp = diff(p, t);
    Expr a0 = pgcd(p, dp, t);
    Expr b = quo(p, a0);
    Expr c = quo(dp, a0);
    Expr d = tg(sub(c, diff(b, t)));
    vector<Expr> out;
    while (deg(b, t) > 0) {
        Expr a = pgcd(b, d, t);
        out.push_back(a);
        b = quo(b, a);
        c = quo(d, a);
        d = tg(sub(c, diff(b, t)));
    }
    return out;
}

Expr gauss_to_sym(const Expr& e) {
    auto [re, im] = split_ri(expand(e));
    return expand(add(re, mul(E->isym, im)));
}
Expr sym_to_gauss(const Expr& e) {
    auto cs = coefficients(expand(e), {E->isym});
    if (cs.empty()) return ZERO();
    vector<Expr> terms;
    for (auto& [k, c] : cs) terms.push_back(mul(c, P(E->I, k[0])));
    return tg(addv(terms));
}

vector<Expr> const_atoms(const Expr& e) {
    vector<Expr> out, stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr n = stack.back();
        stack.pop_back();
        if (seen.count(n)) continue;
        seen.insert(n);
        Kind k = n.kind();
        if ((k == Kind::Call || k == Kind::Constant || k == Kind::Pow) && !has_free(n)) {
            out.push_back(n);
            continue;
        }
        for (const Expr& a : argsv(n)) stack.push_back(a);
    }
    return out;
}

// _res_guard (risch.py): throw Undecided before a resultant whose FLINT call would run for minutes or gigabytes (it
// cannot be interrupted): m^4 sqrt(N Lmax (Lmin + 1)) >= 4e7 with m the larger degree in t, N the product over the other
// symbols (not z) of the degree bound mp deg_v(q) + mq deg_v(p) + 1 of the resultant, L the leaf counts. Integer
// arithmetic with saturation, exactly as the Python reference.
void res_guard(const Expr& pn, const Expr& qn, const Expr& t, const Expr& z) {
    vector<Expr> syms{t};
    ExprSet all = fs(pn);
    for (const Expr& e : fs(qn)) all.insert(e);
    vector<Expr> others;
    for (const Expr& e : all)
        if (e != t && e != z) others.push_back(e);
    syms.insert(syms.end(), others.begin(), others.end());
    auto degs = [&](const Expr& e) {
        vector<long> d(syms.size(), 0);
        ExprSet f = fs(e);
        bool dep = false;
        for (const Expr& s : syms) dep = dep || f.count(s);
        if (!dep) return d;
        bool first = true;
        for (auto& [k, v] : coefficients(e, syms)) {
            for (size_t i = 0; i < syms.size(); ++i) d[i] = first ? k[i] : std::max(d[i], k[i]);
            first = false;
        }
        return d;
    };
    vector<long> dp = degs(pn), dq = degs(qn);
    long mp = dp[0], mq = dq[0], m = std::max(mp, mq);
    typedef unsigned __int128 U;
    const U lim = (U)1600000000000000ULL;          // (4e7)^2
    bool big = false;
    U v = 1;
    auto mulsat = [&](U f) {                       // v < lim and f < lim before the product: no overflow
        if (big || v == 0) return;                 // a zero degree makes the product 0
        if (f >= lim) { big = true; return; }
        v *= f;
        if (v >= lim) big = true;
    };
    for (int i = 0; i < 8; ++i) mulsat((U)std::max(m, 0L));
    for (size_t i = 1; i < syms.size() && !big; ++i) {
        long b = mp * dq[i] + mq * dp[i] + 1;
        mulsat((U)std::max(b, 0L));
    }
    long lp = wolfsymb::leaf_count(pn), lq = wolfsymb::leaf_count(qn);
    mulsat((U)std::max(lp, lq));
    mulsat((U)(std::min(lp, lq) + 1));
    if (big) throw Undecided{"resultant too large (degree bound)"};
}

// _res: the resultant in t (Gaussian numbers and constant atoms allowed)
Expr res(const Expr& p, const Expr& q, const Expr& t) {
    Expr pn = frac(tg(p)).first, qn = frac(tg(q)).first;
    vector<Expr> ap = const_atoms(pn), atoms = ap;
    for (const Expr& a : const_atoms(qn))
        if (std::find(ap.begin(), ap.end(), a) == ap.end()) atoms.push_back(a);
    if (!atoms.empty()) {
        size_t n = std::min(atoms.size(), E->tb->katoms.size());
        for (size_t i = 0; i < n; ++i) {
            pn = replace(pn, atoms[i], E->tb->katoms[i]);
            qn = replace(qn, atoms[i], E->tb->katoms[i]);
        }
        Expr r = res(pn, qn, t);
        ExprMap<Expr> back;
        for (size_t i = 0; i < n; ++i) back[E->tb->katoms[i]] = atoms[i];
        return tg(substitute(r, back));
    }
    res_guard(pn, qn, t, E->Zs);
    if (has_i(pn) || has_i(qn)) return sym_to_gauss(resultant(gauss_to_sym(pn), gauss_to_sym(qn), t));
    return tg(resultant(pn, qn, t));
}

// _alg_gcd: gcd(A, B) in (K[z]/(phi))[t], monic in t
Expr alg_gcd(const Expr& A, const Expr& B, const Expr& t, const Expr& phi, const Expr& z,
             const std::function<void()>& tick) {
    auto red = [&](const Expr& e) {
        tick();
        return prem(tg(e), phi, z);
    };
    auto inv = [&](const Expr& e) {
        auto [s, g] = xgcd(e, phi, z);
        return tg(div(s, g));
    };
    auto coeffs = [&](const Expr& p) {
        vector<Expr> cs;
        for (const Expr& c : cl(p, t)) cs.push_back(red(c));
        while (!cs.empty() && cs.back() == ZERO()) cs.pop_back();
        return cs;
    };
    vector<Expr> a = coeffs(A), b = coeffs(B);
    while (!b.empty()) {
        Expr il = inv(b.back());
        while (a.size() >= b.size() && !a.empty()) {
            Expr c = red(mul(a.back(), il));
            size_t sh = a.size() - b.size();
            for (size_t j = 0; j < b.size(); ++j) a[sh + j] = red(sub(a[sh + j], mul(c, b[j])));
            while (!a.empty() && a.back() == ZERO()) a.pop_back();
        }
        std::swap(a, b);
    }
    if (a.empty()) throw PyInternalError("alg_gcd: zero polynomials");   // a[-1] on an empty list (IndexError)
    Expr il = inv(a.back());
    vector<Expr> out;
    for (const Expr& c : a) out.push_back(red(mul(c, il)));
    return fromcl(out, t);
}

// ---------------------------------------------------------------- the differential field (tower)

enum class KK { Exp, Log, Tan, Atan, Special };
const char* kk_name(KK k) {
    switch (k) {
        case KK::Exp: return "exp";
        case KK::Log: return "log";
        case KK::Tan: return "tan";
        case KK::Atan: return "atan";
        default: return "special";
    }
}

struct Kernel {
    KK kind;
    Expr sym, arg, deriv, orig;
    bool has_group = false;
    Facs group;            // log kernels: the factors of the argument
    bool has_unit = false;
    Expr unit_w, unit_U;   // tan kernels: the unit angle (output form) and its value in the tower
    bool half = true;
    Expr out;              // special kernels
    Expr aux;              // tan kernels with T = tan(w): the cos(w) symbol
    std::set<long> ns;
    bool hyp = false;
    bool pure = false;     // log kernels: orig = log of arg itself (no exp factor was split off)
};

struct Tower {
    Expr x;
    std::deque<Kernel> kernels;
    ExprSet symset;
    bool const_ok = true;
    vector<pair<Expr, Expr>> cexp;
    vector<pair<Expr, Expr>> bcs;   // tracked branch constants (W11-3): symbol, log(u) - back(M)

    explicit Tower(const Expr& x_) : x(x_) { symset.insert(x); }

    Kernel& add(Kernel k) {
        kernels.push_back(std::move(k));
        symset.insert(kernels.back().sym);
        return kernels.back();
    }
    vector<Expr> syms() const {
        vector<Expr> v{x};
        for (const Kernel& k : kernels) v.push_back(k.sym);
        return v;
    }
    Expr D(const Expr& e0) const {
        Expr e = tg(e0);
        ExprSet f = fs(e);
        Expr r = f.count(x) ? diff(e, x) : ZERO();
        for (const Kernel& k : kernels)
            if (f.count(k.sym)) r = wolfsymb::add(r, mul(k.deriv, diff(e, k.sym)));
        return tg(r);
    }
    bool is_const(const Expr& e) const {
        for (const Expr& s : fsyms(e))
            if (symset.count(s)) return false;
        return true;
    }
    int level(const Expr& e) const {
        ExprSet f = fs(e);
        for (int i = (int)kernels.size(); i > 0; --i)
            if (f.count(kernels[i - 1].sym)) return i;
        return 0;
    }
    const Expr& t(int k) const { return k == 0 ? x : kernels[k - 1].sym; }
    Expr const_exp(const Expr& c0) {
        for (auto& [base, s] : cexp) {
            auto q = numv(tg(div(c0, base)));
            if (q) {
                if (nint(*q)) return P(s, nget(*q));
                const_ok = false;
            }
        }
        if (cexp.size() >= E->tb->cexp.size()) return fexp(c0);
        Expr s = E->tb->cexp[cexp.size()];
        cexp.push_back({c0, s});
        return s;
    }
    Expr back(const Expr& e) const {
        ExprMap<Expr> m;
        for (auto& [base, s] : cexp) m[s] = fexp(base);
        for (auto& [s, o] : bcs) m[s] = o;
        for (const Kernel& k : kernels) m[k.sym] = k.kind == KK::Special ? k.out : k.orig;
        return m.empty() ? e : substitute(e, m);
    }
    string show(const Expr& e) const {
        try {
            return str(back(tg(e)));
        } catch (const OperationAborted&) {
            throw;
        } catch (...) {
            return str(e);
        }
    }
    string field(int k) const {
        string gens;
        for (int i = 0; i < k; ++i) gens += (i ? ", " : "") + str(kernels[i].orig);
        return "Q(i)(" + str(x) + (gens.empty() ? "" : ", " + gens) + ")";
    }
};

Expr prod(const Facs& facs) {
    Expr r = ONE();
    for (auto& [p, e] : facs) r = mul(r, P(p, e));
    return r;
}

// _group_ratio: lam with rest = lam * group as factor lists, else null
optional<Expr> group_ratio(const Facs& rest, const Kernel* k, const Tower& T) {
    if (!k || !k->has_group || rest.size() != k->group.size()) return std::nullopt;
    const Facs& group = k->group;
    optional<Expr> lam;
    std::set<size_t> used;
    for (auto& [p, e] : rest) {
        optional<pair<size_t, long>> hit;
        for (size_t i = 0; i < group.size(); ++i) {
            if (used.count(i)) continue;
            Expr r = tg(div(p, group[i].first));
            if (T.is_const(r)) {
                hit = pair<size_t, long>{i, group[i].second};
                break;
            }
        }
        if (!hit) return std::nullopt;
        used.insert(hit->first);
        Expr l = div(N(e), N(hit->second));   // rational(e, f)
        if (!lam) lam = l;
        else if (tg(sub(*lam, l)) != ZERO()) return std::nullopt;
    }
    return lam;
}
optional<Expr> group_ratio_pair(const Expr& p, const Expr& q, const Tower& T) {
    Kernel k;
    k.has_group = true;
    k.group = {{q, 1}};
    return group_ratio({{p, 1}}, &k, T);
}

// _eliminate_cos: F(T, C) even in C = cos(w), with C^2 = 1/(1 + T^2)
Expr eliminate_cos(const Expr& F, const Expr& T_, const Expr& C) {
    if (!infs(F, C)) return F;
    auto [n, d] = frac(tg(F));
    vector<vector<pair<long, Expr>>> out;
    for (const Expr& p : {n, d}) {
        vector<pair<long, Expr>> cs;
        if (infs(p, C)) {
            for (auto& [k, v] : coefficients(p, {C})) cs.push_back({k[0], v});
        } else {
            cs.push_back({0, p});
        }
        out.push_back(cs);
    }
    std::set<long> pars;
    for (auto& cs : out)
        for (auto& [k, v] : cs) pars.insert(((k % 2) + 2) % 2);
    if (pars.size() != 1) throw CosOdd{};
    long shift = *pars.begin() == 1 ? 1 : 0;
    Expr w = div(N(1), add(N(1), P(T_, 2)));
    vector<Expr> resv;
    for (auto& cs : out) {
        vector<Expr> terms;
        for (auto& [k, v] : cs) {
            long q = k - shift;
            long fq = q >= 0 ? q / 2 : -((-q + 1) / 2);
            terms.push_back(mul(v, P(w, fq)));
        }
        resv.push_back(addv(terms));
    }
    return tg(div(resv[0], resv[1]));
}

// _inverse_cleanup: tan(atan(u)) -> u
Expr inverse_cleanup(Expr F) {
    for (const Expr& n : nodes(F))
        if (is_call(n, Builtin::Tan) && is_call(as<CallNode>(n).args[0], Builtin::ATan))
            F = replace(F, n, as<CallNode>(as<CallNode>(n).args[0]).args[0]);
    return F;
}

// ---------------------------------------------------------------- the builder (_Builder)

const std::set<string> kTrig = {"sin", "cos", "tan", "sec", "csc", "cot"};
const std::set<string> kHyp = {"sinh", "cosh", "tanh", "sech", "csch", "coth"};

Expr pick6(const string& name, const Expr& s, const Expr& c) {
    if (name == "sin" || name == "sinh") return s;
    if (name == "cos" || name == "cosh") return c;
    if (name == "tan" || name == "tanh") return div(s, c);
    if (name == "sec" || name == "sech") return div(N(1), c);
    if (name == "csc" || name == "csch") return div(N(1), s);
    return div(c, s);
}

// _real_expr: evidently real for real x and real parameters (no imaginary unit; numbers, symbols, sums, products,
// integer powers, exp, sin, cos, sinh, cosh, atan, tanh).
bool real_expr(const Expr& e) {
    if (has_i(e)) return false;
    for (const Expr& n : nodes(e)) {
        switch (n.kind()) {
            case Kind::Number: case Kind::Symbol: case Kind::Constant: case Kind::Add: case Kind::Mul: break;
            case Kind::Pow: {
                const auto& pw = as<PowNode>(n);
                auto q = pw.exp.kind() == Kind::Number ? numv(pw.exp) : std::nullopt;
                if (!(q && nint(*q))) return false;
                break;
            }
            case Kind::Call: {
                Builtin b = as<CallNode>(n).head->builtin;
                if (b == Builtin::Exp || b == Builtin::Sin || b == Builtin::Cos || b == Builtin::Sinh ||
                    b == Builtin::Cosh || b == Builtin::ATan || b == Builtin::Tanh)
                    break;
                return false;
            }
            default: return false;
        }
    }
    return true;
}

// _log_number: log(|v|) of a rational as sum k log(prime) (v = n/d, both below 2^31)
void log_number_terms(long n, long sg, vector<Expr>& out) {
    for (long p = 2; n > 1 && p * p <= n; ++p) {
        long k = 0;
        while (n % p == 0) {
            n /= p;
            ++k;
        }
        if (k) out.push_back(mul(N(sg * k), flog(N(p))));
    }
    if (n > 1) out.push_back(mul(N(sg), flog(N(n))));
}

// _exact_log_const: log(c) for a rational c != 0 (+ i pi for c < 0), else null
optional<Expr> exact_log_const(const Expr& c) {
    auto v = numv(c);
    if (!v || fmpq_is_zero(v->re())) return std::nullopt;
    if (fmpz_bits(fmpq_numref(v->re())) > 31 || fmpz_bits(fmpq_denref(v->re())) > 31) return std::nullopt;
    long n = std::labs(fmpz_get_si(fmpq_numref(v->re()))), d = nden(*v);
    vector<Expr> terms;
    log_number_terms(n, 1, terms);
    log_number_terms(d, -1, terms);
    if (nsgn(*v) < 0) terms.push_back(mul(E->I, constant(E->c, ConstantId::Pi)));
    return terms.empty() ? ZERO() : addv(terms);
}

struct Builder {
    Tower T;
    bool rn;
    ExprMap<Expr> memo;
    vector<Seed> seeds;
    std::set<string> full_tan;
    size_t max_kernels;

    Builder(const Expr& x, bool rn_, vector<Seed> seeds_, std::set<string> full, size_t maxk = 24)
        : T(x), rn(rn_), seeds(std::move(seeds_)), full_tan(std::move(full)), max_kernels(maxk) {}

    Kernel& new_kernel(KK kind, const Expr& arg, const std::function<Expr(const Expr&)>& deriv_of_sym,
                       const Expr& orig) {
        if (T.kernels.size() >= max_kernels) throw Unsupported{"too many kernels"};
        Kernel k;
        k.kind = kind;
        k.sym = E->tb->ksyms[T.kernels.size()];
        k.arg = arg;
        k.orig = orig;
        k.deriv = tg(deriv_of_sym(k.sym));
        return T.add(std::move(k));
    }

    // _relation: rational r_j with dU = sum r_j dV_j
    optional<vector<Expr>> relation(const Expr& dU, const vector<Expr>& dvs) {
        if (dvs.empty()) return std::nullopt;
        vector<Expr> us;
        for (size_t i = 0; i < dvs.size(); ++i) us.push_back(sym("wsRischR" + std::to_string(i)));
        vector<Expr> terms;
        for (size_t i = 0; i < dvs.size(); ++i) terms.push_back(mul(us[i], dvs[i]));
        Expr e = tg(sub(dU, addv(terms)));
        Expr num = frac(e).first;
        ExprSet f = fs(num);
        vector<Expr> syms;
        for (const Expr& s : T.syms())
            if (f.count(s)) syms.push_back(s);
        vector<Expr> eqs;
        if (!syms.empty()) {
            for (auto& [k, v] : coefficients(num, syms)) eqs.push_back(v);
        } else {
            eqs.push_back(num);
        }
        vector<Expr> real_eqs;
        for (const Expr& q : eqs) {
            auto [a, b] = split_ri(expand(q));
            for (const Expr& v : {a, b})
                if (v != ZERO()) real_eqs.push_back(v);
        }
        if (real_eqs.empty()) return vector<Expr>(us.size(), ZERO());
        LinearSolution sol;
        try {
            sol = solve_linear(real_eqs, us, "auto");
        } catch (const OperationAborted&) {
            throw;
        } catch (const Error&) {
            return std::nullopt;
        }
        if (!sol.consistent || !sol.free.empty()) return std::nullopt;
        vector<Expr> out;
        for (size_t i = 0; i < us.size(); ++i) {
            Expr v = tg(sol.values[i]);
            if (!numv(v)) return std::nullopt;
            out.push_back(v);
        }
        return out;
    }

    Expr exp_kernel(const Expr& U0, const Expr& u_orig) {
        Expr U = tg(U0);
        if (T.is_const(U)) return fexp(u_orig);
        Expr dU = T.D(U);
        vector<Expr> dvs;
        vector<pair<bool, Kernel*>> tags;   // (is exp, kernel)
        for (Kernel& k : T.kernels)
            if (k.kind == KK::Exp) {
                dvs.push_back(div(k.deriv, k.sym));
                tags.push_back({true, &k});
            }
        for (Kernel& k : T.kernels)
            if (k.kind == KK::Log) {
                dvs.push_back(k.deriv);
                tags.push_back({false, &k});
            }
        auto rel = relation(dU, dvs);
        bool any_nz = false;
        if (rel)
            for (const Expr& r : *rel) any_nz = any_nz || r != ZERO();
        if (rel && any_nz) {
            Expr out = ONE(), c0 = U;
            for (size_t i = 0; i < rel->size(); ++i) {
                const Expr& r = (*rel)[i];
                if (r == ZERO()) continue;
                Num q = *numv(r);
                bool isexp = tags[i].first;
                Kernel* k = tags[i].second;
                c0 = sub(c0, mul(r, isexp ? k->arg : k->sym));
                if (!nint(q)) {
                    if (!isexp) throw Unsupported{"an algebraic power"};
                    vector<Expr> oa = argsv(k->orig);
                    if (oa.empty()) throw PyInternalError("exp kernel without argument");
                    throw Rebase{Seed{oa[0], nden(q), false}};
                }
                out = mul(out, P(isexp ? k->sym : k->arg, nget(q)));
            }
            c0 = tg(c0);
            if (!T.is_const(c0)) throw Unsupported{"exponential relation"};
            if (c0 != ZERO()) out = mul(out, T.const_exp(c0));
            return tg(out);
        }
        return new_kernel(KK::Exp, U, [&](const Expr& s) { return mul(dU, s); }, fexp(u_orig)).sym;
    }

    // _branch: M + C for log(u_orig) = M + C where the tower image M dropped a locally constant C (exact when
    // known, else a tracked constant with image log(u_orig) - back(M); const_ok false: C may be 0)
    Expr branch(const Expr& u_orig, const Expr& M, const optional<Expr>& exact) {
        if (exact) return tg(wolfsymb::add(M, *exact));
        if (T.bcs.size() >= E->tb->bcs.size()) throw Unsupported{"too many branch constants"};
        Expr s = E->tb->bcs[T.bcs.size()];
        T.bcs.push_back({s, sub(flog(u_orig), T.back(M))});
        T.const_ok = false;
        return tg(wolfsymb::add(M, s));
    }

    Expr log_kernel(const Expr& U0, const Expr& u_orig) {
        Expr U = tg(U0);
        if (T.is_const(U)) return flog(u_orig);
        auto [cst, facs] = factor_list(U, !rn || has_i(U));
        vector<Kernel*> exps;
        for (Kernel& k : T.kernels)
            if (k.kind == KK::Exp) exps.push_back(&k);
        Expr result = ZERO();
        Expr exp_part = ONE();
        bool exp_real = true;
        Facs rest;
        for (auto& [p, e] : facs) {
            if (T.is_const(p)) continue;
            Kernel* k = nullptr;
            for (Kernel* s : exps) {
                Expr r = tg(div(p, s->sym));
                if (r.kind() == Kind::Number || T.is_const(tg(div(p, s->sym)))) {
                    k = s;
                    break;
                }
            }
            if (k && p.kind() == Kind::Symbol) {
                result = wolfsymb::add(result, mul(N(e), k->arg));
                exp_part = mul(exp_part, P(k->sym, e));
                if (exp_real) {
                    vector<Expr> oa = argsv(k->orig);
                    exp_real = !oa.empty() && real_expr(oa[0]);
                }
                continue;
            }
            rest.push_back({p, e});
        }
        if (rest.empty()) {
            Expr M = tg(result);
            return branch(u_orig, M, exp_real ? exact_log_const(tg(div(U, exp_part))) : std::nullopt);
        }
        for (Kernel& k : T.kernels) {
            if (k.kind != KK::Log) continue;
            if (auto lam = group_ratio(rest, &k, T)) {
                optional<Expr> exact;
                auto lv = numv(*lam);
                if (result == ZERO() && k.pure && lv && nint(*lv) && nget(*lv) == 1) {
                    Expr c = tg(div(U, k.arg));
                    auto cv = numv(c);
                    if (T.is_const(c) && cv && nsgn(*cv) > 0) exact = exact_log_const(c);
                }
                return branch(u_orig, tg(wolfsymb::add(result, mul(*lam, k.sym))), exact);
            }
        }
        bool overlap = false;
        for (Kernel& k : T.kernels) {
            if (k.kind != KK::Log || overlap) continue;
            for (auto& [q, f] : k.group) {
                for (auto& [p, e] : rest)
                    if (group_ratio_pair(p, q, T)) {
                        overlap = true;
                        break;
                    }
                if (overlap) break;
            }
        }
        if (!overlap) {
            Expr arg, orig;
            if (result == ZERO()) {
                arg = U;
                orig = flog(u_orig);
            } else {
                arg = tg(mul(cst, prod(rest)));
                // exact on the real line (see the Python reference): theta = log(u) - result
                orig = sub(flog(u_orig), T.back(result));
            }
            bool pure = result == ZERO();
            Kernel& k = new_kernel(KK::Log, arg, [&](const Expr&) { return div(T.D(arg), arg); }, orig);
            k.has_group = true;
            k.group = rest;
            k.pure = pure;
            return tg(wolfsymb::add(result, k.sym));
        }
        for (auto& [p, e] : rest) {
            optional<Expr> hit;
            for (Kernel& k : T.kernels) {
                if (k.kind == KK::Log && k.has_group && k.group.size() == 1 && group_ratio({{p, 1}}, &k, T)) {
                    hit = mul(k.sym, *group_ratio({{p, 1}}, &k, T));
                    break;
                }
            }
            if (!hit) {
                for (Kernel& k : T.kernels)
                    if (k.kind == KK::Log)
                        for (auto& [q, f] : k.group)
                            if (group_ratio_pair(p, q, T)) throw Unsupported{"log arguments sharing factors"};
                Expr pp = p;
                Kernel& k = new_kernel(KK::Log, pp, [&](const Expr&) { return div(T.D(pp), pp); }, flog(T.back(pp)));
                k.has_group = true;
                k.group = {{pp, 1}};
                k.pure = true;
                hit = k.sym;
            }
            result = wolfsymb::add(result, mul(N(e), *hit));
        }
        // a product of principal logs is the log of the product only up to 2 pi i n(x): tracked
        return branch(u_orig, tg(result), std::nullopt);
    }

    struct TanGroup {
        Kernel* k;
        long n;
        Expr c0;
    };
    TanGroup tan_group(const Expr& U, const Expr& w_orig) {
        Expr dU = T.D(U);
        for (Kernel& k : T.kernels) {
            if (k.kind != KK::Tan) continue;
            Expr du = T.D(k.unit_U);
            Expr r = tg(div(dU, du));
            auto q = numv(r);
            if (!q) continue;
            Expr c0 = tg(sub(U, mul(r, k.unit_U)));
            if (!T.is_const(c0)) continue;
            if (!nint(*q)) throw Rebase{Seed{k.unit_w, nden(*q), true}};
            return {&k, nget(*q), c0};
        }
        bool half = !full_tan.count(str(w_orig));
        Kernel* kp;
        if (half) {
            kp = &new_kernel(KK::Tan, div(U, N(2)),
                             [&](const Expr& s) { return div(mul(dU, add(N(1), P(s, 2))), N(2)); },
                             ftan(div(w_orig, N(2))));
        } else {
            kp = &new_kernel(KK::Tan, U, [&](const Expr& s) { return mul(dU, add(N(1), P(s, 2))); }, ftan(w_orig));
            size_t na = 0;
            for (const Kernel& kk : T.kernels)
                if (kk.aux) ++na;
            kp->aux = E->tb->aux[na];
        }
        kp->has_unit = true;
        kp->unit_w = w_orig;
        kp->unit_U = U;
        kp->half = half;
        return {kp, 1, ZERO()};
    }

    pair<Expr, Expr> sin_cos(const Kernel& k, long n) const {
        const Expr& T_ = k.sym;
        Expr s1, c1;
        if (k.half) {
            s1 = div(mul(N(2), T_), add(N(1), P(T_, 2)));
            c1 = div(sub(N(1), P(T_, 2)), add(N(1), P(T_, 2)));
        } else {
            c1 = k.aux;
            s1 = mul(T_, c1);
        }
        long m = n < 0 ? -n : n;
        Expr cs = ZERO(), ss = ZERO();
        fmpz_t bin;
        fmpz_init(bin);
        for (long j = 0; j <= m; ++j) {
            fmpz_bin_uiui(bin, (ulong)m, (ulong)j);
            Expr term = mul(mul(numx(Num(bin)), P(c1, m - j)), P(s1, j));
            switch (j % 4) {
                case 0: cs = wolfsymb::add(cs, term); break;
                case 1: ss = wolfsymb::add(ss, term); break;
                case 2: cs = sub(cs, term); break;
                default: ss = sub(ss, term); break;
            }
        }
        fmpz_clear(bin);
        if (n < 0) ss = neg(ss);
        return {tg(ss), tg(cs)};
    }

    Expr trig_rn(const string& name, const Expr& u) {
        Expr U = conv(u);
        TanGroup g = tan_group(tg(U), u);
        g.k->ns.insert(g.n < 0 ? -g.n : g.n);
        auto [s, c] = sin_cos(*g.k, g.n);
        if (g.c0 != ZERO()) {
            Expr s2 = wolfsymb::add(mul(s, fcos(g.c0)), mul(c, fsin(g.c0)));
            Expr c2 = sub(mul(c, fcos(g.c0)), mul(s, fsin(g.c0)));
            s = s2;
            c = c2;
        }
        return tg(pick6(name, s, c));
    }

    Expr conv(const Expr& e) {
        auto it = memo.find(e);
        if (it != memo.end()) return it->second;
        Expr r = conv_(e);
        memo.emplace(e, r);
        return r;
    }

    Expr conv_(const Expr& e) {
        const Expr& x = T.x;
        if (!infs(e, x)) {
            Kind k = e.kind();
            if (k == Kind::Number || k == Kind::Symbol || k == Kind::Constant) return e;
            if (k == Kind::Add || k == Kind::Mul) {
                vector<Expr> a;
                for (const Expr& v : argsv(e)) a.push_back(conv(v));
                return tg(rebuild_like(e, a));
            }
            if (k == Kind::Pow) {
                const auto& pw = as<PowNode>(e);
                auto q = numv(pw.exp);
                if (pw.exp.kind() == Kind::Number && q && nint(*q)) return tg(pow(conv(pw.base), pw.exp));
                if (pw.base.kind() == Kind::Number) T.const_ok = false;
            }
            return e;
        }
        Kind k = e.kind();
        if (k == Kind::Symbol) return e;
        if (k == Kind::Add) {
            vector<Expr> a;
            for (const Expr& v : argsv(e)) a.push_back(conv(v));
            return tg(addv(a));
        }
        if (k == Kind::Mul) {
            Expr r = ONE();
            for (const Expr& v : argsv(e)) r = mul(r, conv(v));
            return tg(r);
        }
        if (k == Kind::Pow) {
            const auto& pw = as<PowNode>(e);
            optional<Num> q = pw.exp.kind() == Kind::Number ? numv(pw.exp) : std::nullopt;
            if (q && nint(*q)) return tg(P(conv(pw.base), nget(*q)));
            if (q || pw.exp.kind() == Kind::Number) throw Unsupported{"algebraic function"};
            return conv(fexp(mul(pw.exp, flog(pw.base))));
        }
        if (k != Kind::Call) throw Unsupported{string("node ") + (k == Kind::Number ? "number" : "other")};
        const CallNode& cn = as<CallNode>(e);
        const string& name = cn.head->name;
        if (cn.head->builtin == Builtin::None) throw Unsupported{"function " + name};
        if (cn.args.size() != 1) throw Unsupported{"function " + name};
        const Expr& u = cn.args[0];
        if (name == "exp") return exp_kernel(conv(u), u);
        if (name == "log") return log_kernel(conv(u), u);
        if (kHyp.count(name)) {
            Expr Ek = exp_kernel(conv(u), u);
            for (Kernel& kk : T.kernels)
                if (kk.kind == KK::Exp && kk.sym == Ek) kk.hyp = true;
            Expr s = div(sub(Ek, div(N(1), Ek)), N(2));
            Expr c = div(add(Ek, div(N(1), Ek)), N(2));
            return tg(pick6(name, s, c));
        }
        if (kTrig.count(name)) {
            if (rn) return trig_rn(name, u);
            Expr Ek = exp_kernel(tg(mul(E->I, conv(u))), mul(E->I, u));
            Expr s = div(sub(Ek, div(N(1), Ek)), mul(N(2), E->I));
            Expr c = div(add(Ek, div(N(1), Ek)), N(2));
            return tg(pick6(name, s, c));
        }
        if (name == "atanh" || name == "acoth") {
            bool at = name == "atanh";
            Expr v = at ? u : div(N(1), u);
            Expr U = conv(v);
            Expr a = log_kernel(add(N(1), U), add(N(1), at ? u : div(N(1), u)));
            Expr b = log_kernel(sub(N(1), U), sub(N(1), at ? u : div(N(1), u)));
            return tg(div(sub(a, b), N(2)));
        }
        if (name == "atan" || name == "acot") {
            Expr v = name == "atan" ? u : div(N(1), u);
            Expr U = conv(v);
            if (rn) {
                for (Kernel& kk : T.kernels)
                    if (kk.kind == KK::Atan && tg(sub(kk.arg, U)) == ZERO()) return kk.sym;
                return new_kernel(KK::Atan, U, [&](const Expr&) { return div(T.D(U), add(N(1), P(U, 2))); },
                                  fatan(v)).sym;
            }
            Expr a = log_kernel(sub(N(1), mul(E->I, U)), sub(N(1), mul(E->I, v)));
            Expr b = log_kernel(add(N(1), mul(E->I, U)), add(N(1), mul(E->I, v)));
            return tg(mul(div(E->I, N(2)), sub(a, b)));
        }
        throw Unsupported{"function " + name};
    }

    Expr build(const Expr& f0) {
        Expr f = inverse_cleanup(f0);
        for (const Seed& s : seeds) {
            if (s.tan) {
                Expr wl = div(s.w, N(s.L));
                tan_group(tg(conv(wl)), wl);
            } else {
                conv(fexp(div(s.w, N(s.L))));
            }
        }
        Expr F = conv(f);
        for (Kernel& k : T.kernels)
            if (k.kind == KK::Tan && k.aux) F = eliminate_cos(F, k.sym, k.aux);
        return tg(F);
    }
};

// _build: the tower, restarting with a smaller unit when an argument is a fractional multiple of another
std::unique_ptr<Builder> build(const Expr& f, const Expr& x, bool rn, Expr& F) {
    vector<Seed> seeds;
    for (int round = 0; round < 6; ++round) {
        auto b = std::make_unique<Builder>(x, rn, seeds, std::set<string>{});
        try {
            F = b->build(f);
            return b;
        } catch (Rebase& r) {
            seeds.push_back(r.seed);
        } catch (CosOdd&) {
            return nullptr;
        }
    }
    throw Unsupported{"rebase loop"};
}

// _build_rn: tan(w) instead of tan(w/2) where the integrand is pi-periodic in w
std::unique_ptr<Builder> build_rn(const Expr& f, const Expr& x, Expr& F) {
    auto b = build(f, x, true, F);
    if (!b) throw PyInternalError("'NoneType' object has no attribute 'T'");
    vector<string> units;
    for (const Kernel& k : b->T.kernels)
        if (k.kind == KK::Tan) units.push_back(str(k.unit_w));
    for (const string& u : units) {
        auto b2 = std::make_unique<Builder>(x, true, b->seeds, std::set<string>{u});
        Expr F2;
        try {
            F2 = b2->build(f);
        } catch (CosOdd&) {
            continue;
        } catch (Rebase&) {
            continue;
        } catch (Unsupported&) {
            continue;
        }
        b = std::move(b2);
        F = F2;
    }
    return b;
}

// ---------------------------------------------------------------- exact integers (_integer_solution)

struct Zi {
    fmpz_t v;
    Zi() { fmpz_init(v); }
    Zi(long a) { fmpz_init_set_si(v, a); }
    Zi(const Zi& o) { fmpz_init_set(v, o.v); }
    Zi& operator=(const Zi& o) {
        if (this != &o) fmpz_set(v, o.v);
        return *this;
    }
    ~Zi() { fmpz_clear(v); }
    bool zero() const { return fmpz_is_zero(v); }
};

// Integers m with sum c_i m_i + c0 = 0 (rows) and sum c_i m_i + c0 in Z (integral), by a column Hermite form.
optional<vector<Zi>> integer_solution(const vector<pair<vector<Num>, Num>>& rows,
                                      const vector<pair<vector<Num>, Num>>& integral, size_t n) {
    size_t p = integral.size();
    vector<pair<vector<Num>, Num>> full;
    for (auto& [c, c0] : rows) {
        vector<Num> r = c;
        r.resize(n + p, Num(0));
        full.push_back({r, -c0});
    }
    for (size_t j = 0; j < p; ++j) {
        vector<Num> r = integral[j].first;
        for (size_t k = 0; k < p; ++k) r.push_back(k == j ? Num(-1) : Num(0));
        full.push_back({r, -integral[j].second});
    }
    size_t Nn = n + p;
    vector<vector<Zi>> A;
    vector<Zi> b;
    for (auto& [c, rhs] : full) {
        Zi L(1);
        for (const Num& v : c) fmpz_lcm(L.v, L.v, fmpq_denref(v.re()));
        fmpz_lcm(L.v, L.v, fmpq_denref(rhs.re()));
        auto scaled = [&](const Num& v) {
            Zi z;
            fmpz_divexact(z.v, L.v, fmpq_denref(v.re()));
            fmpz_mul(z.v, z.v, fmpq_numref(v.re()));
            return z;
        };
        vector<Zi> row;
        for (const Num& v : c) row.push_back(scaled(v));
        A.push_back(row);
        b.push_back(scaled(rhs));
    }
    vector<vector<Zi>> U(Nn, vector<Zi>(Nn));
    for (size_t i = 0; i < Nn; ++i) fmpz_one(U[i][i].v);
    Zi tmp;
    auto colop = [&](size_t dst, size_t src, const Zi& q) {
        for (auto& row : A) fmpz_submul(row[dst].v, q.v, row[src].v);
        for (auto& row : U) fmpz_submul(row[dst].v, q.v, row[src].v);
    };
    auto swapc = [&](size_t c1, size_t c2) {
        for (auto& row : A) fmpz_swap(row[c1].v, row[c2].v);
        for (auto& row : U) fmpz_swap(row[c1].v, row[c2].v);
    };
    vector<pair<size_t, size_t>> piv;
    size_t col = 0;
    for (size_t i = 0; i < A.size(); ++i) {
        if (col >= Nn) break;
        while (true) {
            long best = -1;
            for (size_t c = col; c < Nn; ++c)
                if (!A[i][c].zero() && (best < 0 || fmpz_cmpabs(A[i][c].v, A[i][best].v) < 0)) best = (long)c;
            if (best < 0) break;
            if ((size_t)best != col) swapc((size_t)best, col);
            bool done = true;
            for (size_t c = col + 1; c < Nn; ++c) {
                if (!A[i][c].zero()) {
                    Zi q;
                    fmpz_fdiv_q(q.v, A[i][c].v, A[i][col].v);
                    colop(c, col, q);
                    if (!A[i][c].zero()) done = false;
                }
            }
            if (done) break;
        }
        if (!A[i][col].zero()) {
            piv.push_back({i, col});
            ++col;
        }
    }
    vector<Zi> y(Nn);
    std::map<size_t, size_t> pivrow(piv.begin(), piv.end());
    for (size_t i = 0; i < A.size(); ++i) {
        auto pr = pivrow.find(i);
        Zi s = b[i];
        for (size_t c = 0; c < Nn; ++c)
            if (pr == pivrow.end() || c != pr->second) fmpz_submul(s.v, A[i][c].v, y[c].v);
        if (pr != pivrow.end()) {
            size_t c = pr->second;
            if (!fmpz_divisible(s.v, A[i][c].v)) return std::nullopt;
            fmpz_fdiv_q(y[c].v, s.v, A[i][c].v);
        } else if (!s.zero()) {
            return std::nullopt;
        }
    }
    vector<Zi> z(n);
    for (size_t r = 0; r < n; ++r)
        for (size_t c = 0; c < Nn; ++c) fmpz_addmul(z[r].v, U[r][c].v, y[c].v);
    return z;
}

// _take_group: remove lam * (the factor group of a log kernel) from rest
optional<Expr> take_group(vector<pair<Expr, Expr>>& rest, const Kernel& k, const Tower& T) {
    if (!k.has_group || k.group.empty()) return std::nullopt;
    vector<size_t> idx;
    optional<Expr> lam;
    for (auto& [q, f] : k.group) {
        long hit = -1;
        for (size_t i = 0; i < rest.size(); ++i)
            if (std::find(idx.begin(), idx.end(), i) == idx.end() && T.is_const(tg(div(rest[i].first, q)))) {
                hit = (long)i;
                break;
            }
        if (hit < 0) return std::nullopt;
        Expr l = tg(div(rest[hit].second, N(f)));
        if (!lam) lam = l;
        else if (tg(sub(*lam, l)) != ZERO()) return std::nullopt;
        idx.push_back((size_t)hit);
    }
    std::sort(idx.rbegin(), idx.rend());
    for (size_t i : idx) rest.erase(rest.begin() + (long)i);
    return lam;
}

// _log_to_atan: Rioboo's conversion (Bronstein 2.8)
Expr log_to_atan(const Expr& A, const Expr& B, const Expr& t) {
    auto [q, r] = pdivmod(A, B, t);
    if (r == ZERO()) return mul(N(2), fatan(tg(div(A, B))));
    if (deg(A, t) < deg(B, t)) return log_to_atan(tg(neg(B)), A, t);
    Expr g = pgcd(A, B, t);
    auto ee = ext_euclid(B, tg(neg(A)), g, t);
    if (!ee) throw PyInternalError("cannot unpack non-iterable NoneType object");
    auto [Dq, Cc] = *ee;
    return wolfsymb::add(mul(N(2), fatan(tg(div(wolfsymb::add(mul(A, Dq), mul(B, Cc)), g)))), log_to_atan(Dq, Cc, t));
}

Expr lcm_den(const vector<Expr>& exprs) {
    Expr L = ONE();
    for (const Expr& e : exprs) {
        Expr d = frac(tg(e)).second;
        if (d == ONE() || !has_free(d)) continue;
        Expr g = has_free(L) ? gcd_poly(L, d) : ONE();
        L = tg(div(mul(L, d), g));
    }
    return L;
}

// ---------------------------------------------------------------- the transcendental Risch algorithm (_Risch)

struct Log {
    Expr phi, S;
    optional<Expr> alpha;
    int level;
};
using Logs = vector<Log>;

struct LinSol {          // a LinearSolution read as Python's dict view
    bool consistent = true;
    ExprMap<Expr> pivots;   // unknown -> value (pivot unknowns only)
    ExprSet free;
};
LinSol to_lin(const LinearSolution& s) {
    LinSol r;
    r.consistent = s.consistent;
    r.free = ExprSet(s.free.begin(), s.free.end());
    if (s.consistent)
        for (size_t i = 0; i < s.unknowns.size(); ++i)
            if (!r.free.count(s.unknowns[i])) r.pivots[s.unknowns[i]] = s.values[i];
    return r;
}

struct Risch {
    Tower& T;
    explicit Risch(Tower& t) : T(t) {}

    void tick() const {
        if (past_deadline()) throw Undecided{"time limit"};
    }
    string kind(int k) const { return k == 0 ? "base" : kk_name(T.kernels[k - 1].kind); }
    bool is_exp(int k) const { return k > 0 && T.kernels[k - 1].kind == KK::Exp; }
    bool is_log(int k) const { return k > 0 && T.kernels[k - 1].kind == KK::Log; }
    Expr du(int k) const {
        const Kernel& kk = T.kernels[k - 1];
        return tg(div(kk.deriv, kk.sym));
    }
    pair<Expr, Expr> split(const Expr& den, int k) const {
        const Expr& t = T.t(k);
        if (is_exp(k)) {
            long m = ord(den, t);
            if (0 < m && m < 100000000L) return {P(t, m), tg(div(den, P(t, m)))};
        }
        return {ONE(), den};
    }

    pair<Expr, Logs> integrate(const Expr& f0, int k) {
        tick();
        Expr f = tg(f0);
        if (f == ZERO()) return {ZERO(), {}};
        k = std::min(k, T.level(f));
        if (k == 0) return int_rational(f);
        if (!is_exp(k) && !is_log(k)) throw Undecided{"kernel " + kind(k)};
        auto [g, h, r] = hermite(f, k);
        auto [logs, rem] = residue(h, k);
        Expr p = tg(wolfsymb::add(r, rem));
        pair<Expr, Logs> GL = is_log(k) ? int_prim_poly(p, k) : int_exp_laurent(p, k);
        Logs all = logs;
        all.insert(all.end(), GL.second.begin(), GL.second.end());
        return {tg(wolfsymb::add(g, GL.first)), all};
    }

    pair<Expr, Logs> int_rational(const Expr& f) {
        const Expr& x = T.x;
        auto [g, h, r] = hermite(f, 0);
        auto lr = residue(h, 0);
        Expr Pp = ZERO();
        if (r != ZERO()) {
            vector<Expr> terms;
            for (auto& [kk, c] : laurent(r, x)) terms.push_back(div(mul(c, P(x, kk + 1)), N(kk + 1)));
            Pp = addv(terms);
        }
        return {tg(wolfsymb::add(g, Pp)), lr.first};
    }

    std::tuple<Expr, Expr, Expr> hermite(const Expr& f, int k) {
        const Expr& t = T.t(k);
        auto [A, Dd] = frac(tg(f));
        auto [sp, dn] = split(Dd, k);
        auto [q, r] = pdivmod(A, Dd, t);
        Expr fsv, a;
        if (sp != ONE() && deg(dn, t) > 0) {
            auto ee = ext_euclid(dn, sp, r, t);
            if (!ee) throw Undecided{"partial fractions"};
            fsv = tg(div(ee->first, sp));
            a = ee->second;
        } else if (sp != ONE()) {
            fsv = tg(div(r, Dd));
            a = ZERO();
        } else {
            fsv = ZERO();
            a = r;
        }
        Expr g = ZERO(), h = ZERO(), qq = ZERO();
        if (a != ZERO()) {
            Expr lcd = lc(dn, t);
            Expr d = tg(div(dn, lcd));
            a = tg(div(a, lcd));
            vector<Expr> sq = sqf(d, t);
            for (size_t i = 2; i <= sq.size(); ++i) {
                const Expr& v = sq[i - 1];
                if (deg(v, t) <= 0) continue;
                Expr u = quo(d, P(v, (long)i));
                Expr Dv = T.D(v);
                for (long j = (long)i - 1; j > 0; --j) {
                    tick();
                    auto ee = ext_euclid(tg(mul(u, Dv)), v, tg(div(neg(a), N(j))), t);
                    if (!ee) throw Undecided{"Hermite reduction"};
                    auto [b, c] = *ee;
                    g = wolfsymb::add(g, div(b, P(v, j)));
                    a = tg(sub(mul(N(-j), c), mul(u, T.D(b))));
                }
                d = tg(mul(u, v));
            }
            auto [q2, rr] = pdivmod(a, d, t);
            qq = q2;
            h = tg(div(rr, d));
        }
        return {tg(g), h, tg(wolfsymb::add(wolfsymb::add(q, qq), fsv))};
    }

    pair<Logs, Expr> residue(const Expr& h0, int k) {
        const Expr& t = T.t(k);
        Expr h = tg(h0);
        if (h == ZERO()) return {{}, ZERO()};
        auto [a0, d0] = frac(h);
        Expr lcd = lc(d0, t);
        Expr d = tg(div(d0, lcd)), a = tg(div(a0, lcd));
        Expr Dd = T.D(d);
        Expr Pp = tg(sub(a, mul(E->Zs, Dd)));
        Expr R = tg(res(d, Pp, t));
        Laurent cs = laurent(R, E->Zs);
        if (cs.empty() || cs.rbegin()->first == 0) throw Undecided{"degenerate resultant"};
        Expr Rm = tg(div(R, cs.at(lmax(cs))));
        for (auto& [kk, c] : laurent(Rm, E->Zs))
            if (!T.is_const(c))
                throw NonElem{"residue criterion: the part " + T.show(h) + " has residues at the roots of " +
                              T.show(Rm) + " = 0 (in z), which are not constant, so its integral is not elementary over " +
                              T.field(k)};
        Logs logs;
        Expr rem = ZERO();
        auto fl = factor_list(frac(Rm).first, has_i(Rm));
        for (auto& [phi, e] : fl.second) {
            long n = deg(phi, E->Zs);
            if (n <= 0) continue;
            Laurent pc = laurent(phi, E->Zs);
            Expr S, tr;
            if (n == 1) {
                Expr alpha = tg(div(neg(lget(pc, 0)), pc.at(1)));
                S = pgcd(d, tg(sub(a, mul(alpha, Dd))), t);
                logs.push_back({phi, S, alpha, k});
                tr = alpha;
            } else {
                S = alg_gcd(d, Pp, t, phi, E->Zs, [this] { tick(); });
                logs.push_back({phi, S, std::nullopt, k});
                tr = tg(div(neg(lget(pc, n - 1)), pc.at(n)));
            }
            if (is_exp(k)) rem = sub(rem, mul(mul(tr, N(deg(S, t))), du(k)));
        }
        return {logs, tg(rem)};
    }

    pair<Expr, Logs> int_prim_poly(Expr p, int k) {
        const Expr& t = T.t(k);
        Expr G = ZERO();
        vector<Expr> cs;
        while (true) {
            tick();
            cs = cl(p, t);
            if (cs.size() <= 1) break;
            long m = (long)cs.size() - 1;
            Expr a = cs.back();
            Expr b, c;
            try {
                std::tie(b, c) = limited(a, k - 1, k);
            } catch (NonElem& e) {
                throw NonElem{"Liouville (primitive case): the coefficient " + T.show(a) + " of " + T.show(t) + "^" +
                              std::to_string(m) + " has no antiderivative b + c " + T.show(t) + " with b in " +
                              T.field(k - 1) + " and c constant (" + e.msg + ")"};
            }
            Expr q0 = tg(wolfsymb::add(mul(div(c, N(m + 1)), P(t, m + 1)), mul(b, P(t, m))));
            G = wolfsymb::add(G, q0);
            p = tg(sub(p, T.D(q0)));
            if (deg(p, t) >= m) throw Undecided{"primitive polynomial reduction"};
        }
        Expr p0 = cs.empty() ? ZERO() : cs[0];
        auto [G0, L0] = integrate(p0, k - 1);
        return {tg(wolfsymb::add(G, G0)), L0};
    }

    pair<Expr, Logs> int_exp_laurent(const Expr& p, int k) {
        const Expr& t = T.t(k);
        Expr dk = du(k);
        Expr G = ZERO();
        Laurent cs = laurent(p, t);
        vector<long> order;
        for (auto& [i, v] : cs) order.push_back(i);
        std::stable_sort(order.begin(), order.end(), [](long a, long b) { return -std::abs(a) < -std::abs(b); });
        for (long i : order) {
            if (i == 0) continue;
            Expr f = tg(mul(N(i), dk));
            optional<Expr> y = rde(f, cs.at(i), k - 1);
            if (!y)
                throw NonElem{"Risch differential equation: the coefficient of " + T.show(t) + "^" + std::to_string(i) +
                              " needs y in " + T.field(k - 1) + " with y' + (" + T.show(f) + ") y = " +
                              T.show(cs.at(i)) + ", and there is none"};
            G = wolfsymb::add(G, mul(*y, P(t, i)));
        }
        auto [G0, L0] = integrate(lget(cs, 0), k - 1);
        return {tg(wolfsymb::add(G, G0)), L0};
    }

    // -- logarithms
    struct Absorbed {
        Expr absorbed;
        vector<pair<Expr, Expr>> rest;
        bool alg;
    };
    Absorbed absorb(const Logs& logs, int maxlev) {
        Expr absorbed = ZERO();
        vector<pair<Expr, Expr>> rest;
        bool alg = false;
        for (const Log& lg : logs) {
            vector<pair<Expr, Expr>> pairs;
            if (lg.alpha) {
                pairs.push_back({*lg.alpha, lg.S});
            } else if (!infs(lg.S, E->Zs)) {
                Laurent pc = laurent(lg.phi, E->Zs);
                long n = lmax(pc);
                pairs.push_back({tg(div(neg(lget(pc, n - 1)), pc.at(n))), lg.S});
            } else {
                alg = true;
                rest.push_back({lg.S, ONE()});
                continue;
            }
            for (auto& [alpha, S] : pairs) {
                auto fl = factor_list(S, true);
                for (auto& [p, e] : fl.second) {
                    if (T.is_const(p)) continue;
                    const Kernel* hit = nullptr;
                    if (p.kind() == Kind::Symbol)
                        for (int i = 0; i < maxlev && i < (int)T.kernels.size(); ++i)
                            if (T.kernels[i].kind == KK::Exp && T.kernels[i].sym == p) hit = &T.kernels[i];
                    if (hit) {
                        absorbed = wolfsymb::add(absorbed, mul(mul(alpha, N(e)), hit->arg));
                        continue;
                    }
                    bool found = false;
                    for (auto& item : rest)
                        if (T.is_const(tg(div(p, item.first)))) {
                            item.second = tg(wolfsymb::add(item.second, mul(alpha, N(e))));
                            found = true;
                            break;
                        }
                    if (!found) rest.push_back({p, tg(mul(alpha, N(e)))});
                }
            }
        }
        vector<pair<Expr, Expr>> kept;
        for (auto& it : rest)
            if (tg(it.second) != ZERO()) kept.push_back(it);
        rest = kept;
        for (int i = 0; i < maxlev && i < (int)T.kernels.size(); ++i) {
            const Kernel& kk = T.kernels[i];
            if (kk.kind == KK::Log && !rest.empty()) {
                if (auto lam = take_group(rest, kk, T)) absorbed = wolfsymb::add(absorbed, mul(*lam, kk.sym));
            }
        }
        return {tg(absorbed), rest, alg};
    }

    // limited(a, lev, kidx): (b, c) with a = D b + c D(t_kidx); kidx = 0 means none
    pair<Expr, Expr> limited(const Expr& a0, int lev, int kidx) {
        Expr a = tg(a0);
        if (a == ZERO()) return {ZERO(), ZERO()};
        auto [G, L] = integrate(a, lev);
        Absorbed ab = absorb(L, lev);
        Expr c = ZERO();
        if (kidx != 0 && !ab.rest.empty()) {
            if (auto lam = take_group(ab.rest, T.kernels[kidx - 1], T)) c = *lam;
        }
        if (!ab.rest.empty()) {
            if (ab.alg) throw Undecided{"algebraic residues"};
            string names;
            for (size_t i = 0; i < ab.rest.size() && i < 3; ++i)
                names += (i ? ", " : "") + string("log(") + T.show(ab.rest[i].first) + ")";
            throw NonElem{"the integral of " + T.show(a) + " needs the new logarithm(s) " + names};
        }
        return {tg(wolfsymb::add(G, ab.absorbed)), c};
    }

    optional<Expr> int_prim_nolog(Expr c, int lev, long n) {
        const Expr& t = T.t(lev);
        Expr q = ZERO();
        while (c != ZERO()) {
            tick();
            long m = deg(c, t);
            Expr a = lc(c, t);
            Expr b, cc;
            try {
                std::tie(b, cc) = limited(a, lev - 1, lev);
            } catch (NonElem&) {
                return std::nullopt;
            }
            if ((cc != ZERO() && m + 1 > n) || m > n) return std::nullopt;
            Expr q0 = tg(wolfsymb::add(mul(div(cc, N(m + 1)), P(t, m + 1)), mul(b, P(t, m))));
            q = wolfsymb::add(q, q0);
            Expr c2 = tg(sub(c, T.D(q0)));
            if (deg(c2, t) >= m && c2 != ZERO()) throw Undecided{"primitive no-log reduction"};
            c = c2;
        }
        return tg(q);
    }

    // -- logarithmic derivatives: (ms, z) with beta = sum m_i w_i + D(z)/z
    using LD = optional<pair<vector<Expr>, Expr>>;

    LD log_deriv(const Expr& beta0, int lev, vector<Expr> ws) {
        Expr beta = tg(beta0);
        for (Expr& w : ws) w = tg(w);
        int mx = T.level(beta);
        for (const Expr& w : ws) mx = std::max(mx, T.level(w));
        lev = std::min(lev, mx);
        if (lev == 0) return log_deriv_base(beta, ws);
        const Expr& t = T.t(lev);
        if (!is_exp(lev) && !is_log(lev)) throw Undecided{"parametric logarithmic derivative"};
        for (const Expr& w : ws)
            if (T.level(w) >= lev) return log_deriv_high(beta, lev, ws);
        auto [num, den] = frac(beta);
        auto [sp, dn] = split(den, lev);
        if (sp != ONE()) return std::nullopt;
        auto [Pq, r] = pdivmod(num, den, t);
        Expr z1 = ONE();
        if (r != ZERO() && deg(den, t) > 0) {
            Expr hh = tg(div(r, den));
            auto [a0, d0] = frac(hh);
            Expr lcd = lc(d0, t);
            Expr d = tg(div(d0, lcd)), a = tg(div(a0, lcd));
            if (deg(pgcd(d, diff(d, t), t), t) > 0) return std::nullopt;
            Expr Dd = T.D(d);
            Expr R = tg(res(d, tg(sub(a, mul(E->Zs, Dd))), t));
            Laurent cs = laurent(R, E->Zs);
            Expr Rm = tg(div(R, cs.at(lmax(cs))));
            for (auto& [kk, c] : laurent(Rm, E->Zs))
                if (!T.is_const(c)) return std::nullopt;
            for (auto& [phi, e] : factor_list(frac(Rm).first).second) {
                if (deg(phi, E->Zs) != 1) return std::nullopt;
                Laurent pc = laurent(phi, E->Zs);
                auto v = numv(tg(div(neg(lget(pc, 0)), pc.at(1))));
                if (!v || !nint(*v)) return std::nullopt;
                z1 = mul(z1, P(pgcd(d, tg(sub(a, mul(N(nget(*v)), Dd))), t), nget(*v)));
            }
        }
        Expr rest = tg(sub(beta, div(T.D(z1), z1)));
        Laurent cs = laurent(rest, t);
        for (auto& [kk, v] : cs)
            if (kk != 0) return std::nullopt;
        vector<Expr> ws2 = ws;
        if (is_exp(lev)) ws2.push_back(du(lev));
        LD sub_ = log_deriv(lget(cs, 0), lev - 1, ws2);
        if (!sub_) return std::nullopt;
        auto& [ms, z0] = *sub_;
        Expr tail = is_exp(lev) ? P(t, nget(*numv(ms.back()))) : ONE();
        Expr z = tg(mul(mul(z0, z1), tail));
        return pair<vector<Expr>, Expr>{vector<Expr>(ms.begin(), ms.begin() + (long)ws.size()), z};
    }

    // linear equations (real parts) from conditions in the tower's monomials
    LD log_deriv_high(const Expr& beta, int lev, const vector<Expr>& ws) {
        const Expr& t = T.t(lev);
        Undecided und{"parametric logarithmic derivative (logarithmic derivatives over the top kernel)"};
        vector<size_t> hi, lo;
        for (size_t i = 0; i < ws.size(); ++i) (T.level(ws[i]) >= lev ? hi : lo).push_back(i);
        vector<Expr> us;
        for (size_t i = 0; i < hi.size(); ++i) us.push_back(sym("wsRischM" + std::to_string(i)));
        vector<std::tuple<Expr, Expr, Expr>> parts{hermite(beta, lev)};
        for (size_t i : hi) parts.push_back(hermite(ws[i], lev));
        auto comb = [&](int j) {
            vector<Expr> terms;
            for (size_t i = 0; i < us.size(); ++i) {
                const auto& pp = parts[i + 1];
                const Expr& v = j == 0 ? std::get<0>(pp) : j == 1 ? std::get<1>(pp) : std::get<2>(pp);
                terms.push_back(mul(us[i], v));
            }
            const auto& p0 = parts[0];
            const Expr& v0 = j == 0 ? std::get<0>(p0) : j == 1 ? std::get<1>(p0) : std::get<2>(p0);
            return tg(sub(v0, addv(terms)));
        };
        Expr G = comb(0), H = comb(1), Rr = comb(2);
        vector<Expr> conds{G};
        if (Rr != ZERO())
            for (auto& [kk, v] : laurent(Rr, t))
                if (kk != 0) conds.push_back(v);
        vector<Expr> ks;
        if (H != ZERO()) {
            vector<Expr> hs;
            for (auto& pp : parts) hs.push_back(std::get<1>(pp));
            Expr Dn = lcm_den(hs);
            Dn = monic(tg(Dn), t);
            if (deg(Dn, t) > 0) {
                Expr A = tg(mul(H, Dn));
                Expr dD = T.D(Dn);
                for (auto& [q, e] : factor_list(Dn, true).second) {
                    if (deg(q, t) <= 0) continue;
                    auto [inv, g] = xgcd(prem(dD, q, t), q, t);
                    if (deg(g, t) > 0) throw und;
                    vector<Expr> rho = cl(prem(tg(mul(A, inv)), q, t), t);
                    Expr kq = sym("wsRischQ" + std::to_string(ks.size()));
                    ks.push_back(kq);
                    for (size_t j = 0; j < rho.size(); ++j) conds.push_back(j == 0 ? tg(sub(rho[j], kq)) : rho[j]);
                    if (rho.empty()) conds.push_back(neg(kq));
                }
            }
        }
        vector<Expr> unknowns = us;
        unknowns.insert(unknowns.end(), ks.begin(), ks.end());
        ExprSet uset(unknowns.begin(), unknowns.end());
        vector<Expr> eqs;
        for (Expr c : conds) {
            c = tg(c);
            if (c == ZERO()) continue;
            Expr num = frac(c).first;
            for (const Expr& s : fsyms(num))
                if (!uset.count(s) && !T.symset.count(s)) throw und;
            ExprSet f = fs(num);
            vector<Expr> syms;
            for (const Expr& v : T.syms())
                if (f.count(v)) syms.push_back(v);
            vector<Expr> qs;
            if (!syms.empty())
                for (auto& [k, v] : coefficients(num, syms)) qs.push_back(v);
            else
                qs.push_back(num);
            for (Expr q : qs) {
                q = expand(q);
                vector<Expr> vs;
                if (has_i(q)) {
                    auto [a, b] = split_ri(q);
                    vs = {a, b};
                } else {
                    vs = {q};
                }
                for (Expr v : vs) {
                    v = tg(v);
                    if (v != ZERO()) eqs.push_back(v);
                }
            }
        }
        LinSol sol;
        if (!eqs.empty()) {
            try {
                sol = to_lin(solve_linear(eqs, unknowns, "auto"));
            } catch (const OperationAborted&) {
                throw;
            } catch (const Error&) {
                throw und;
            }
            if (!sol.consistent) return std::nullopt;
        } else {
            sol.free = uset;
        }
        for (const Expr& u : us)
            if (sol.free.count(u)) throw und;
        vector<Expr> ms_hi;
        for (const Expr& u : us) {
            auto v = numv(tg(sol.pivots.at(u)));
            if (!v) throw und;
            if (!nint(*v)) return std::nullopt;
            ms_hi.push_back(N(nget(*v)));
        }
        vector<Expr> terms;
        for (size_t j = 0; j < hi.size(); ++j) terms.push_back(mul(ms_hi[j], ws[hi[j]]));
        Expr rest = tg(sub(beta, addv(terms)));
        vector<Expr> wlo;
        for (size_t i : lo) wlo.push_back(ws[i]);
        LD sub_ = log_deriv(rest, lev, wlo);
        if (!sub_) return std::nullopt;
        vector<Expr> ms(ws.size(), ZERO());
        for (size_t j = 0; j < hi.size(); ++j) ms[hi[j]] = ms_hi[j];
        for (size_t j = 0; j < lo.size(); ++j) ms[lo[j]] = sub_->first[j];
        return pair<vector<Expr>, Expr>{ms, sub_->second};
    }

    Expr nu(const Expr& f) {
        auto [g, h, r] = hermite(f, 0);
        return tg(wolfsymb::add(T.D(g), r));
    }

    LD log_deriv_base(const Expr& beta, const vector<Expr>& ws) {
        const Expr& x = T.x;
        Expr nb = nu(beta);
        vector<optional<Expr>> ms;
        if (!ws.empty()) {
            vector<Expr> nws;
            for (const Expr& w : ws) nws.push_back(nu(w));
            vector<Expr> us;
            for (size_t i = 0; i < ws.size(); ++i) us.push_back(sym("wsRischM" + std::to_string(i)));
            vector<Expr> terms;
            for (size_t i = 0; i < us.size(); ++i) terms.push_back(mul(us[i], nws[i]));
            Expr e = tg(sub(nb, addv(terms)));
            Expr num = frac(e).first;
            vector<Expr> eqs0;
            if (infs(num, x)) {
                for (auto& [k, v] : coefficients(num, {x})) eqs0.push_back(v);
            } else {
                eqs0.push_back(num);
            }
            vector<Expr> eqs;
            for (const Expr& q : eqs0) {
                if (q == ZERO()) continue;
                if (has_i(q)) {
                    auto [a, b] = split_ri(expand(q));
                    if (a != ZERO()) eqs.push_back(a);
                    if (b != ZERO()) eqs.push_back(b);
                } else {
                    eqs.push_back(q);
                }
            }
            LinSol sol;
            if (!eqs.empty()) {
                sol = to_lin(solve_linear(eqs, us, "auto"));
                if (!sol.consistent) return std::nullopt;
            } else {
                sol.free = ExprSet(us.begin(), us.end());
            }
            for (size_t i = 0; i < us.size(); ++i) {
                if (sol.free.count(us[i])) {
                    if (tg(ws[i]) == ZERO()) {
                        ms.push_back(ZERO());
                        continue;
                    }
                    ms.push_back(std::nullopt);
                    continue;
                }
                auto v = numv(tg(sol.pivots.at(us[i])));
                if (!v || !nint(*v)) return std::nullopt;
                ms.push_back(N(nget(*v)));
            }
            bool anynone = false;
            for (auto& m : ms) anynone = anynone || !m;
            if (anynone) {
                vector<Expr> trial;
                for (auto& m : ms) trial.push_back(m ? *m : ZERO());
                vector<Expr> t2;
                for (size_t i = 0; i < ws.size(); ++i) t2.push_back(mul(trial[i], ws[i]));
                auto z = simple_log_deriv(tg(sub(beta, addv(t2))));
                if (z) return pair<vector<Expr>, Expr>{trial, *z};
                return log_deriv_lattice(beta, ws, eqs, us);
            }
        } else if (nb != ZERO()) {
            return std::nullopt;
        }
        vector<Expr> msv;
        for (auto& m : ms) msv.push_back(*m);
        Expr s;
        if (!ws.empty()) {
            vector<Expr> t2;
            for (size_t i = 0; i < ws.size(); ++i) t2.push_back(mul(msv[i], ws[i]));
            s = tg(sub(beta, addv(t2)));
        } else {
            s = beta;
        }
        auto z = simple_log_deriv(s);
        if (!z) return std::nullopt;
        return pair<vector<Expr>, Expr>{msv, *z};
    }

    LD log_deriv_lattice(const Expr& beta, const vector<Expr>& ws, const vector<Expr>& eqs, const vector<Expr>& us) {
        const Expr& x = T.x;
        Undecided und{"parametric logarithmic derivative (several free integers)"};
        vector<Expr> hs;
        vector<Expr> all{beta};
        all.insert(all.end(), ws.begin(), ws.end());
        for (const Expr& f : all) hs.push_back(tg(std::get<1>(hermite(f, 0))));
        ExprSet uset(us.begin(), us.end());
        for (const Expr& h : hs)
            for (const Expr& s : fsyms(h))
                if (s != x) throw und;
        for (const Expr& q : eqs)
            for (const Expr& s : fsyms(q))
                if (!uset.count(s)) throw und;
        Expr Dl = lcm_den(hs);
        Dl = has_free(Dl) ? monic(tg(Dl), x) : ONE();
        vector<pair<vector<Num>, Num>> rows, integral;
        auto lin = [&](const Expr& e0) {
            Expr e = tg(e0);
            bool dep = false;
            for (const Expr& s : fsyms(e)) dep = dep || uset.count(s);
            vector<pair<vector<long>, Expr>> cs;
            if (dep) cs = coefficients(e, us);
            else cs.push_back({vector<long>(us.size(), 0), e});
            vector<Num> row(us.size(), Num(0));
            Num c0(0);
            for (auto& [key, v] : cs) {
                auto fv = numv(tg(v));
                long s = 0;
                for (long kk : key) s += kk;
                if (!fv || s > 1) throw und;
                if (s == 0) {
                    c0 = *fv;
                } else {
                    auto pos = std::find(key.begin(), key.end(), 1L);
                    if (pos == key.end()) throw PyValueError("1 is not in list");
                    row[pos - key.begin()] = *fv;
                }
            }
            return pair<vector<Num>, Num>{row, c0};
        };
        for (const Expr& q : eqs) rows.push_back(lin(q));
        if (deg(Dl, x) > 0) {
            bool gauss = false;
            for (const Expr& h : hs) gauss = gauss || has_i(h);
            vector<Expr> A;
            for (const Expr& h : hs) A.push_back(tg(mul(h, Dl)));
            for (const Expr& a : A) {
                Expr den = frac(a).second;
                if (den != ONE() && has_free(den)) throw und;
            }
            Expr dD = diff(Dl, x);
            for (auto& [q, e] : factor_list(Dl, gauss).second) {
                if (deg(q, x) <= 0) continue;
                auto [inv, g] = xgcd(prem(dD, q, x), q, x);
                if (deg(g, x) > 0) throw und;
                vector<vector<Expr>> resv;
                for (const Expr& a : A) resv.push_back(cl(prem(tg(mul(a, inv)), q, x), x));
                long n = deg(q, x);
                for (long j = 0; j < n; ++j) {
                    vector<Expr> terms{(size_t)j < resv[0].size() ? resv[0][j] : ZERO()};
                    for (size_t i = 0; i < us.size(); ++i) {
                        const auto& r_ = resv[i + 1];
                        terms.push_back(mul(neg(us[i]), (size_t)j < r_.size() ? r_[j] : ZERO()));
                    }
                    Expr ex = addv(terms);
                    auto [re_, im_] = split_ri(expand(ex));
                    if (im_ != ZERO()) rows.push_back(lin(im_));
                    if (j >= 1) {
                        if (re_ != ZERO()) rows.push_back(lin(re_));
                    } else {
                        integral.push_back(lin(re_));
                    }
                }
            }
        }
        auto sol = integer_solution(rows, integral, us.size());
        if (!sol) return std::nullopt;
        vector<Expr> ms;
        for (const Zi& v : *sol) ms.push_back(numx(Num(v.v)));
        vector<Expr> t2;
        for (size_t i = 0; i < ws.size(); ++i) t2.push_back(mul(ms[i], ws[i]));
        auto z = simple_log_deriv(tg(sub(beta, addv(t2))));
        if (!z) throw und;
        return pair<vector<Expr>, Expr>{ms, *z};
    }

    optional<Expr> simple_log_deriv(const Expr& s0) {
        const Expr& x = T.x;
        Expr s = tg(s0);
        if (s == ZERO()) return ONE();
        auto [a0, d0] = frac(s);
        if (deg(a0, x) >= deg(d0, x)) return std::nullopt;
        if (deg(pgcd(d0, diff(d0, x), x), x) > 0) return std::nullopt;
        Expr lcd = lc(d0, x);
        Expr d = tg(div(d0, lcd)), a = tg(div(a0, lcd));
        Expr R = tg(res(d, tg(sub(a, mul(E->Zs, diff(d, x)))), x));
        Laurent cs = laurent(R, E->Zs);
        Expr Rm = tg(div(R, cs.at(lmax(cs))));
        Expr z = ONE();
        for (auto& [phi, e] : factor_list(frac(Rm).first, has_i(Rm)).second) {
            if (deg(phi, E->Zs) != 1) return std::nullopt;
            Laurent pc = laurent(phi, E->Zs);
            auto v = numv(tg(div(neg(lget(pc, 0)), pc.at(1))));
            if (!v || !nint(*v)) return std::nullopt;
            z = mul(z, P(pgcd(d, tg(sub(a, mul(N(nget(*v)), diff(d, x)))), x), nget(*v)));
        }
        return tg(z);
    }

    // -- the Risch differential equation D y + f y = g
    optional<Expr> rde(const Expr& f0, const Expr& g0, int lev) {
        tick();
        Expr f = tg(f0), g = tg(g0);
        if (g == ZERO()) return ZERO();
        lev = std::min(lev, std::max(T.level(f), T.level(g)));
        if (f == ZERO()) {
            try {
                return limited(g, lev, 0).first;
            } catch (NonElem&) {
                return std::nullopt;
            }
        }
        if (lev == 0) return rde_base(f, g);
        if (!is_exp(lev) && !is_log(lev)) throw Undecided{"RDE kernel"};
        return rde_tower(f, g, lev);
    }

    Expr weak_normalizer(const Expr& f, int lev) {
        const Expr& t = T.t(lev);
        auto [num, den] = frac(tg(f));
        Expr dn = split(den, lev).second;
        if (deg(dn, t) <= 0) return ONE();
        Expr g = pgcd(dn, diff(dn, t), t);
        Expr dstar = quo(dn, g);
        Expr d1 = monic(quo(dstar, pgcd(dstar, g, t)), t);
        if (deg(d1, t) <= 0) return ONE();
        auto ee = ext_euclid(quo(den, d1), d1, num, t);
        if (!ee) return ONE();
        Expr a = ee->first;
        Expr Dd1 = T.D(d1);
        Expr r = res(tg(sub(a, mul(E->Zs, Dd1))), d1, t);
        Expr q = ONE();
        for (long n : positive_integer_roots(r)) q = mul(q, P(pgcd(tg(sub(a, mul(N(n), Dd1))), d1, t), n));
        return tg(q);
    }

    vector<long> positive_integer_roots(const Expr& r) {
        Expr num = frac(tg(r)).first;
        vector<Expr> others;
        for (const Expr& s : fsyms(num))
            if (T.symset.count(s)) others.push_back(s);
        vector<Expr> polys;
        if (!others.empty())
            for (auto& [k, v] : coefficients(num, others)) polys.push_back(v);
        else
            polys.push_back(num);
        Expr G = polys[0];
        for (size_t i = 1; i < polys.size(); ++i) G = gcd_poly(G, polys[i]);
        std::set<long> out;
        if (!infs(G, E->Zs)) return {};
        for (auto& [p, e] : factor_list(G).second) {
            if (deg(p, E->Zs) == 1) {
                Laurent pc = laurent(p, E->Zs);
                auto v = numv(tg(div(neg(lget(pc, 0)), pc.at(1))));
                if (v && nint(*v) && nsgn(*v) > 0) out.insert(nget(*v));
            }
        }
        return vector<long>(out.begin(), out.end());
    }

    optional<std::tuple<Expr, Expr, Expr, Expr>> normal_denominator(const Expr& f, const Expr& g, int lev) {
        const Expr& t = T.t(lev);
        Expr fd = frac(f).second, gd = frac(g).second;
        Expr dn = split(fd, lev).second, en = split(gd, lev).second;
        Expr p = pgcd(dn, en, t);
        Expr h = tg(div(pgcd(en, diff(en, t), t), pgcd(p, diff(p, t), t)));
        Expr hd = frac(h).second;
        if (hd != ONE() && deg(hd, t) > 0) throw Undecided{"normal denominator"};
        Expr a = tg(mul(dn, h));
        Expr b = tg(sub(mul(mul(dn, h), f), mul(dn, T.D(h))));
        Expr c = tg(mul(mul(dn, P(h, 2)), g));
        Expr cd = frac(c).second;
        Expr cn = split(cd, lev).second;
        if (deg(cn, t) > 0) return std::nullopt;
        return std::tuple<Expr, Expr, Expr, Expr>{a, b, c, h};
    }

    std::tuple<Expr, Expr, Expr, Expr> special_denominator_exp(const Expr& a, const Expr& b, const Expr& c, int lev) {
        const Expr& t = T.t(lev);
        Expr dk = du(lev);
        long nb = b != ZERO() ? ord(b, t) : 1000000000L;
        long nc = ord(c, t);
        long n = std::min(0L, nc - std::min(0L, nb));
        if (nb == 0) {
            Laurent lb = laurent(b, t), la = laurent(a, t);
            if (!lb.count(0) || !la.count(0)) throw PyInternalError("KeyError: 0");
            Expr alpha = tg(div(neg(lb.at(0)), la.at(0)));
            LD r = log_deriv(alpha, lev - 1, {dk});
            if (r) n = std::min(n, nget(*numv(r->first[0])));
        }
        long N_ = std::max({0L, nb < 100000000L ? -nb : 0L, n - nc});
        return {tg(mul(a, P(t, N_))), tg(mul(wolfsymb::add(b, mul(mul(N(n), a), dk)), P(t, N_))),
                tg(mul(c, P(t, N_ - n))), tg(P(t, -n))};
    }

    long bound_degree(const Expr& a, const Expr& b, const Expr& c, int lev) {
        const Expr& t = T.t(lev);
        long da = deg(a, t), db = deg(b, t), dc = deg(c, t);
        long n;
        if (is_exp(lev)) {
            n = std::max(0L, dc - std::max(db, da));
            if (da == db) {
                Expr alpha = tg(div(neg(lc(b, t)), lc(a, t)));
                LD r = log_deriv(alpha, lev - 1, {du(lev)});
                if (r) n = std::max(n, nget(*numv(r->first[0])));
            }
            return n;
        }
        if (db > da) {
            n = std::max(0L, dc - db);
        } else if (db == da) {
            n = std::max(0L, dc - da);
            Expr alpha = tg(div(neg(lc(b, t)), lc(a, t)));
            LD r = log_deriv(alpha, lev - 1, {});
            if (r) {
                Expr z = r->second;
                Expr s = tg(wolfsymb::add(mul(a, T.D(z)), mul(b, z)));
                Expr beta = da >= 1 ? tg(div(neg(lget(laurent(s, t), da - 1)), mul(z, lc(a, t)))) : ZERO();
                optional<Expr> m;
                try {
                    m = limited(beta, lev - 1, lev).second;
                } catch (NonElem&) {
                }
                optional<Num> v = m ? numv(*m) : std::nullopt;
                if (v && nint(*v)) n = std::max(n, nget(*v));
            }
        } else {
            n = std::max(0L, dc - da + 1);
            if (db == da - 1) {
                Expr alpha = tg(div(neg(lc(b, t)), lc(a, t)));
                optional<Expr> m;
                try {
                    m = limited(alpha, lev - 1, lev).second;
                } catch (NonElem&) {
                }
                optional<Num> v = m ? numv(*m) : std::nullopt;
                if (v && nint(*v)) n = std::max(n, nget(*v));
            }
        }
        return n;
    }

    struct Spde {
        Expr b, c;
        long m;
        Expr al, be;
    };
    optional<Spde> spde(Expr a, Expr b, Expr c, long n, int lev) {
        const Expr& t = T.t(lev);
        Expr al = ONE(), be = ZERO();
        while (true) {
            tick();
            if (n < 0) {
                if (tg(c) == ZERO()) return Spde{ZERO(), ZERO(), -1, al, be};
                return std::nullopt;
            }
            if (deg(a, t) <= 0) return Spde{tg(div(b, a)), tg(div(c, a)), n, al, be};
            Expr g = pgcd(a, b, t);
            if (deg(g, t) > 0) {
                auto [qq, rr] = pdivmod(c, g, t);
                if (rr != ZERO()) return std::nullopt;
                a = quo(a, g);
                b = quo(b, g);
                c = qq;
                if (deg(a, t) <= 0) return Spde{tg(div(b, a)), tg(div(c, a)), n, al, be};
            }
            auto ee = ext_euclid(b, a, c, t);
            if (!ee) return std::nullopt;
            auto [r, zz] = *ee;
            be = tg(wolfsymb::add(mul(al, r), be));
            al = tg(mul(al, a));
            n = n - deg(a, t);
            Expr b2 = tg(wolfsymb::add(b, T.D(a)));
            Expr c2 = tg(sub(zz, T.D(r)));
            b = b2;
            c = c2;
        }
    }

    optional<Expr> poly_rde(Expr b, Expr c, long n, int lev) {
        const Expr& t = T.t(lev);
        c = tg(c);
        if (c == ZERO()) return ZERO();
        if (n < 0) return std::nullopt;
        b = tg(b);
        long db = deg(b, t);
        if (db >= 1) {
            Expr q = ZERO(), lb = lc(b, t);
            while (c != ZERO()) {
                tick();
                long m = deg(c, t) - db;
                if (n < 0 || m < 0 || m > n) return std::nullopt;
                Expr p = mul(tg(div(lc(c, t), lb)), P(t, m));
                q = wolfsymb::add(q, p);
                n = m - 1;
                c = tg(sub(sub(c, T.D(p)), mul(b, p)));
            }
            return tg(q);
        }
        if (is_exp(lev)) {
            Expr dk = du(lev);
            Expr q = ZERO();
            for (auto& [i, ci] : laurent(c, t)) {
                if (i < 0 || i > n) return std::nullopt;
                optional<Expr> y = rde(tg(wolfsymb::add(b, mul(N(i), dk))), ci, lev - 1);
                if (!y) return std::nullopt;
                q = wolfsymb::add(q, mul(*y, P(t, i)));
            }
            return tg(q);
        }
        if (b == ZERO()) return int_prim_nolog(c, lev, n);
        LD r = log_deriv(b, lev - 1, {});
        if (r) {
            Expr z = r->second;
            optional<Expr> w = int_prim_nolog(tg(mul(z, c)), lev, n);
            if (!w) return std::nullopt;
            return tg(div(*w, z));
        }
        Expr q = ZERO();
        while (c != ZERO()) {
            tick();
            long m = deg(c, t);
            if (m > n) return std::nullopt;
            optional<Expr> s = rde(b, lc(c, t), lev - 1);
            if (!s) return std::nullopt;
            q = wolfsymb::add(q, mul(*s, P(t, m)));
            n = m - 1;
            c = tg(sub(sub(c, T.D(mul(*s, P(t, m)))), mul(mul(b, *s), P(t, m))));
        }
        return tg(q);
    }

    optional<Expr> rde_base(Expr f, Expr g) {
        const Expr& x = T.x;
        Expr q = weak_normalizer(f, 0);
        if (q != ONE()) {
            Expr f2 = tg(sub(f, div(T.D(q), q)));
            Expr g2 = tg(mul(q, g));
            f = f2;
            g = g2;
        }
        auto nd = normal_denominator(f, g, 0);
        if (!nd) return std::nullopt;
        auto [a, b, c, h] = *nd;
        Expr gg = pgcd(a, b, x);
        if (deg(gg, x) > 0) {
            auto [qq, rr] = pdivmod(c, gg, x);
            if (rr != ZERO()) return std::nullopt;
            a = quo(a, gg);
            b = quo(b, gg);
            c = qq;
        }
        long da = deg(a, x), db = deg(b, x), dc = deg(c, x);
        long n = std::max(0L, dc - std::max(db, da - 1));
        if (db == da - 1) {
            auto v = numv(tg(div(neg(lc(b, x)), lc(a, x))));
            if (v && nint(*v) && nsgn(*v) >= 0) n = std::max(n, nget(*v));
        }
        if (n < 0) return std::nullopt;
        if (n >= 400) throw Undecided{"degree bound"};
        vector<Expr> us(E->tb->usyms.begin(), E->tb->usyms.begin() + n + 1);
        vector<Expr> terms;
        for (long i = 0; i <= n; ++i) terms.push_back(mul(us[i], P(x, i)));
        Expr W = addv(terms);
        Expr num = frac(tg(sub(wolfsymb::add(mul(a, diff(W, x)), mul(b, W)), c))).first;
        vector<Expr> eqs;
        if (infs(num, x)) {
            for (auto& [k, v] : coefficients(num, {x}))
                if (v != ZERO()) eqs.push_back(v);
        } else if (num != ZERO()) {
            eqs.push_back(num);
        }
        LinearSolution raw = solve_linear(eqs, us, "auto");
        LinSol sol = to_lin(raw);
        if (!sol.consistent) return std::nullopt;
        ExprMap<Expr> zero;
        for (const Expr& u : us) zero[u] = N(0);
        Expr Wv = substitute(substitute(W, sol.pivots), zero);
        return tg(div(Wv, mul(h, q)));
    }

    optional<Expr> rde_tower(Expr f, Expr g, int lev) {
        const Expr& t = T.t(lev);
        Expr q = weak_normalizer(f, lev);
        if (q != ONE()) {
            Expr f2 = tg(sub(f, div(T.D(q), q)));
            Expr g2 = tg(mul(q, g));
            f = f2;
            g = g2;
        }
        auto nd = normal_denominator(f, g, lev);
        if (!nd) return std::nullopt;
        auto [a, b, c, h] = *nd;
        Expr hs = ONE();
        if (is_exp(lev)) std::tie(a, b, c, hs) = special_denominator_exp(a, b, c, lev);
        Expr cd = frac(c).second, bd = frac(b).second;
        if ((cd != ONE() && deg(cd, t) > 0) || (bd != ONE() && deg(bd, t) > 0)) throw Undecided{"special denominator"};
        Expr gg = pgcd(a, b, t);
        if (deg(gg, t) > 0) {
            auto [qq, rr] = pdivmod(c, gg, t);
            if (rr != ZERO()) return std::nullopt;
            a = quo(a, gg);
            b = quo(b, gg);
            c = qq;
        }
        long n = bound_degree(a, b, c, lev);
        auto sp = spde(a, b, c, n, lev);
        if (!sp) return std::nullopt;
        optional<Expr> hh = poly_rde(sp->b, sp->c, sp->m, lev);
        if (!hh) return std::nullopt;
        return tg(div(wolfsymb::add(mul(sp->al, *hh), sp->be), mul(mul(hs, h), q)));
    }

    // -- output
    Expr log_expr(const Log& lg) {
        const Expr& t = T.t(lg.level);
        if (lg.alpha) return mul(*lg.alpha, flog(lg.S));
        Laurent pc = laurent(lg.phi, E->Zs);
        if (lmax(pc) != 2) {
            ExprSet used;
            vector<string> names;
            for (const Expr& v : fsyms(lg.S)) names.push_back(str(v));
            for (const Expr& v : fsyms(lg.phi)) names.push_back(str(v));
            string pick;
            for (const char* nm : {"t", "s", "u", "v", "w", "z"})
                if (std::find(names.begin(), names.end(), nm) == names.end()) {
                    pick = nm;
                    break;
                }
            if (pick.empty()) throw PyInternalError("StopIteration");
            Expr z = sym(pick);
            ExprMap<Expr> m{{E->Zs, z}};
            Expr r = fcall(Builtin::RootSum, {substitute(lg.phi, m), mul(z, flog(substitute(lg.S, m))), z});
            try {
                return ratint::root_sum_explicit(r, 600);
            } catch (const OperationAborted&) {
                throw;
            } catch (...) {
                return r;
            }
        }
        Expr c2 = pc.at(2), c1 = lget(pc, 1), c0 = lget(pc, 0);
        Laurent S = laurent(lg.S, E->Zs);
        Expr S0 = lget(S, 0), S1 = lget(S, 1);
        Expr disc = tg(sub(P(c1, 2), mul(mul(N(4), c0), c2)));
        Expr p = tg(div(neg(c1), mul(N(2), c2)));
        bool real = !(has_i(lg.phi) || has_i(lg.S));
        optional<Num> dv = real ? numv(disc) : std::nullopt;
        if (dv && nsgn(*dv) < 0) {
            Expr qv = tg(div(fsqrt(neg(disc)), mul(N(2), c2)));
            Expr A = tg(wolfsymb::add(S0, mul(p, S1))), B = tg(mul(qv, S1));
            return wolfsymb::add(mul(tg(p), flog(tg(wolfsymb::add(P(A, 2), P(B, 2))))), mul(qv, log_to_atan(A, B, t)));
        }
        Expr r = div(fsqrt(disc), mul(N(2), c2));
        Expr pr = wolfsymb::add(p, r), pm = sub(p, r);
        return wolfsymb::add(mul(pr, flog(wolfsymb::add(S0, mul(pr, S1)))),
                             mul(pm, flog(wolfsymb::add(S0, mul(pm, S1)))));
    }
};

// ---------------------------------------------------------------- Risch-Norman (_rn_solve)

pair<long, vector<long>> total_degrees(const Expr& p, const vector<Expr>& syms) {
    bool dep = false;
    ExprSet f = fs(p);
    for (const Expr& s : syms) dep = dep || f.count(s);
    vector<vector<long>> keys;
    if (dep)
        for (auto& [k, v] : coefficients(p, syms)) keys.push_back(k);
    else
        keys.push_back(vector<long>(syms.size(), 0));
    long tot = LONG_MIN;
    vector<long> per(syms.size(), LONG_MIN);
    for (auto& k : keys) {
        long s = 0;
        for (size_t i = 0; i < k.size(); ++i) {
            s += k[i];
            per[i] = std::max(per[i], k[i]);
        }
        tot = std::max(tot, s);
    }
    return {tot, per};
}

// _quadratic_term: (output, derivative) of the scaled arctangent or logarithm A with D A = D y / p
optional<pair<Expr, Expr>> quadratic_term(const Expr& p, const Tower& T) {
    ExprSet f = fs(p);
    vector<Expr> vs;
    for (const Expr& s : T.syms())
        if (f.count(s)) vs.push_back(s);
    if (vs.size() != 1) return std::nullopt;
    const Expr& y = vs[0];
    Laurent cs = laurent(p, y);
    if (lmax(cs) != 2 || cs.begin()->first < 0) return std::nullopt;
    for (auto& [k, c] : cs)
        if (!T.is_const(c)) return std::nullopt;
    Expr a = cs.at(2), b = lget(cs, 1), c = lget(cs, 0);
    Expr disc = tg(sub(P(b, 2), mul(mul(N(4), a), c)));
    auto dv = numv(disc);
    if (!dv || dv->is_zero()) return std::nullopt;
    Expr out;
    if (nsgn(*dv) < 0) {
        Expr s = fsqrt(neg(disc));
        out = mul(div(N(2), s), fatan(tg(div(wolfsymb::add(mul(mul(N(2), a), y), b), s))));
    } else {
        if (fmpz_is_square(fmpq_numref(dv->re())) && fmpz_is_square(fmpq_denref(dv->re()))) return std::nullopt;
        Expr s = fsqrt(disc);
        Expr lin = wolfsymb::add(mul(mul(N(2), a), y), b);
        out = mul(div(N(1), s), flog(tg(div(sub(lin, s), wolfsymb::add(lin, s)))));
    }
    return pair<Expr, Expr>{out, tg(div(T.D(y), p))};
}

Expr mono(const vector<Expr>& syms, const vector<long>& m) {
    Expr r = ONE();
    for (size_t i = 0; i < syms.size(); ++i)
        if (m[i]) r = mul(r, P(syms[i], m[i]));
    return r;
}

// The ansatz monomials (exponent vectors with entry i <= per[i] and total <= dgt) in lexicographic order; when they
// (plus nlin logarithm unknowns) exceed max_unknowns, the first max_unknowns - nlin by total degree (stable; a negative
// count is the Python slice bound). Counted first and built degree by degree (the Python reference does the same), so a
// tower of 20 kernels never builds millions of vectors; false when more than kRnMonoCap are needed.
constexpr long kRnMonoCap = 100000;
constexpr long kRnSystemLeaves = 1200000;   // the most leaves of the ansatz equations handed to solve_linear
bool rn_monomials(const vector<long>& per, long dgt, long nlin, long max_unknowns, vector<vector<long>>& out) {
    const size_t n = per.size();
    vector<vector<double>> suf(n + 1, vector<double>((size_t)dgt + 1, 0.0));   // double: counts may be astronomical
    suf[n][0] = 1;
    for (size_t i = n; i-- > 0;)
        for (long s = 0; s <= dgt; ++s) {
            double c = 0;
            for (long j = 0; j <= std::min(per[i], s); ++j) c += suf[i + 1][(size_t)(s - j)];
            suf[i][(size_t)s] = c;
        }
    double total = 0;
    for (double c : suf[0]) total += c;
    if (total + (double)nlin <= (double)max_unknowns) {
        if (total > (double)kRnMonoCap) return false;
        out.assign(1, {});
        for (size_t i = 0; i < n; ++i) {
            vector<vector<long>> nx;
            for (auto& m : out) {
                long s = 0;
                for (long v : m) s += v;
                for (long j = 0; j <= per[i]; ++j)
                    if (s + j <= dgt) {
                        auto m2 = m;
                        m2.push_back(j);
                        nx.push_back(std::move(m2));
                    }
            }
            out = std::move(nx);
        }
        return true;
    }
    long keep = max_unknowns - nlin;
    double need = keep >= 0 ? (double)keep : std::max(0.0, total + (double)keep);
    if (need > (double)kRnMonoCap) return false;
    const size_t want = (size_t)need;
    out.clear();
    vector<long> pre;
    std::function<void(size_t, long)> gen = [&](size_t i, long rem) {
        if (i == n) {
            out.push_back(pre);
            return;
        }
        for (long j = 0; j <= std::min(per[i], rem); ++j)
            if (suf[i + 1][(size_t)(rem - j)] > 0) {
                pre.push_back(j);
                gen(i + 1, rem - j);
                pre.pop_back();
                if (out.size() >= want) return;
            }
    };
    for (long s = 0; s <= dgt && out.size() < want; ++s) gen(0, s);
    return true;
}

optional<Expr> rn_solve(Tower& T, const Expr& F, const ExprMap<long>& bounds, long max_unknowns) {
    vector<Expr> syms = T.syms();
    auto [num, den] = frac(tg(F));
    Facs dfacs = factor_list(den).second;
    Facs special, normal;
    for (auto& [p, e] : dfacs) {
        if (T.is_const(p)) continue;
        Expr r = tg(div(T.D(p), p));
        Expr rd = frac(r).second;
        bool dep = false;
        for (const Expr& s : fsyms(rd)) dep = dep || T.symset.count(s);
        Expr g = dep ? gcd_poly(rd, p) : ONE();
        bool gdep = false;
        for (const Expr& s : fsyms(g)) gdep = gdep || T.symset.count(s);
        (gdep ? normal : special).push_back({p, e});
    }
    Facs cf = special;
    for (auto& [p, e] : normal)
        if (e > 1) cf.push_back({p, e - 1});
    Expr cden = prod(cf);
    vector<Expr> cands;
    for (auto& [p, e] : normal) cands.push_back(p);
    for (auto& [p, e] : special)
        if (!(p.kind() == Kind::Symbol && T.symset.count(p))) cands.push_back(p);
    for (const Kernel& k : T.kernels) {
        Expr dd;
        if (k.kind == KK::Tan) {
            dd = ONE();
            cands.push_back(wolfsymb::add(N(1), P(k.sym, 2)));
        } else {
            dd = frac(k.deriv).second;
        }
        for (auto& [p, e] : factor_list(dd).second)
            if (!T.is_const(p)) cands.push_back(p);
    }
    vector<Expr> uniq;
    for (const Expr& p : cands) {
        bool dup = false;
        for (const Expr& q : uniq)
            if (T.is_const(tg(div(p, q)))) {
                dup = true;
                break;
            }
        if (!dup)
            for (const Kernel& k : T.kernels)
                if (k.kind == KK::Log && k.group.size() == 1 && T.is_const(tg(div(p, k.group[0].first)))) {
                    dup = true;
                    break;
                }
        if (!dup) uniq.push_back(p);
    }
    vector<pair<Expr, Expr>> lin;
    for (const Expr& p : uniq) {
        lin.push_back({flog(p), tg(div(T.D(p), p))});
        if (auto qt = quadratic_term(p, T)) lin.push_back(*qt);
    }
    auto [tot_n, per_n] = total_degrees(num, syms);
    auto [tot_d, per_d] = total_degrees(den, syms);
    long dg = 1 + std::max(tot_n, tot_d);
    for (int attempt = 0; attempt < 2; ++attempt) {
        if (past_deadline()) return std::nullopt;
        vector<long> per;
        for (size_t i = 0; i < syms.size(); ++i) {
            long b = std::max(per_n[i], per_d[i]) + 1 + attempt;
            auto it = bounds.find(syms[i]);
            if (!bounds.empty() && it != bounds.end()) b = std::min(b, it->second);
            per.push_back(b);
        }
        long dgt = dg + attempt;
        vector<vector<long>> monos;
        if (!rn_monomials(per, dgt, (long)lin.size(), max_unknowns, monos)) return std::nullopt;
        size_t na = std::min(monos.size(), E->tb->asyms.size()), nb = std::min(lin.size(), E->tb->bsyms.size());
        vector<Expr> As(E->tb->asyms.begin(), E->tb->asyms.begin() + (long)na);
        vector<Expr> Bs(E->tb->bsyms.begin(), E->tb->bsyms.begin() + (long)nb);
        Expr Dc = T.D(cden);
        vector<Expr> lcm_in{F};
        for (auto& [o, d] : lin) lcm_in.push_back(d);
        if (!monos.empty()) lcm_in.push_back(div(T.D(mono(syms, monos[0])), cden));
        for (const Kernel& k : T.kernels) lcm_in.push_back(k.deriv);
        lcm_in.push_back(div(Dc, P(cden, 2)));
        Expr L = lcm_den(lcm_in);
        L = tg(mul(L, P(cden, 2)));
        vector<Expr> cols;
        for (auto& m : monos) {
            if (past_deadline()) return std::nullopt;
            Expr mm = mono(syms, m);
            cols.push_back(tg(div(mul(sub(mul(T.D(mm), cden), mul(mm, Dc)), L), P(cden, 2))));
        }
        for (auto& [o, d] : lin) cols.push_back(tg(mul(d, L)));
        Expr rhs = tg(mul(F, L));
        vector<Expr> unknowns = As;
        unknowns.insert(unknowns.end(), Bs.begin(), Bs.end());
        std::map<vector<long>, size_t> key_index;
        vector<vector<Expr>> eqterms;
        auto slot = [&](const vector<long>& key) -> vector<Expr>& {
            auto it = key_index.find(key);
            if (it == key_index.end()) {
                key_index.emplace(key, eqterms.size());
                eqterms.emplace_back();
                return eqterms.back();
            }
            return eqterms[it->second];
        };
        size_t ncol = std::min(unknowns.size(), cols.size());
        for (size_t j = 0; j < ncol; ++j) {
            const Expr& col = cols[j];
            Expr cd = frac(col).second;
            if (cd != ONE()) {
                for (const Expr& s : fsyms(cd))
                    if (T.symset.count(s)) return std::nullopt;
            }
            for (auto& [key, v] : coefficients(col, syms)) slot(key).push_back(mul(unknowns[j], v));
        }
        for (auto& [key, v] : coefficients(rhs, syms)) slot(key).push_back(neg(v));
        vector<Expr> eqs;
        for (auto& vs : eqterms) {
            Expr e = addv(vs);
            if (e != ZERO()) eqs.push_back(e);
        }
        vector<Expr> cterms;
        for (size_t i = 0; i < na; ++i) cterms.push_back(mul(As[i], mono(syms, monos[i])));
        Expr cand = div(addv(cterms), cden);
        {
            long leaves = 0;                // as the Python reference: the exact solve is not interruptible
            for (const Expr& e : eqs) leaves += wolfsymb::leaf_count(e);
            if (leaves > kRnSystemLeaves) return std::nullopt;
        }
        LinearSolution raw;
        try {
            raw = solve_linear(eqs, unknowns, "auto");
        } catch (const OperationAborted&) {
            throw;
        } catch (const Error&) {
            return std::nullopt;
        }
        LinSol sol = to_lin(raw);
        if (!sol.consistent) continue;
        ExprMap<Expr> zero;
        for (const Expr& u : unknowns) zero[u] = N(0);
        Expr val = substitute(substitute(cand, sol.pivots), zero);
        vector<Expr> lterms;
        for (size_t i = 0; i < nb; ++i) lterms.push_back(mul(substitute(substitute(Bs[i], sol.pivots), zero), lin[i].first));
        return wolfsymb::add(tg(val), addv(lterms));
    }
    return std::nullopt;
}

// ---------------------------------------------------------------- CPython's set of small ints (iteration order)

struct PySetInt {
    struct Ent {
        bool active = false, dummy = false;
        long key = 0;
        int64_t hash = 0;
    };
    vector<Ent> table = vector<Ent>(8);
    size_t mask = 7, fill = 0, used = 0;
    static constexpr size_t kLinear = 9;

    static int64_t hash_of(long v) { return v == -1 ? -2 : v; }
    static bool empty(const Ent& e) { return !e.active && !e.dummy; }

    static void insert_clean(vector<Ent>& tab, size_t msk, long key, int64_t hash) {
        size_t perturb = (size_t)hash, i = (size_t)hash & msk;
        while (true) {
            if (empty(tab[i])) {
                tab[i] = {true, false, key, hash};
                return;
            }
            if (i + kLinear <= msk)
                for (size_t j = 1; j <= kLinear; ++j)
                    if (empty(tab[i + j])) {
                        tab[i + j] = {true, false, key, hash};
                        return;
                    }
            perturb >>= 5;
            i = (i * 5 + 1 + perturb) & msk;
        }
    }
    void resize(size_t minused) {
        size_t newsize = 8;
        while (newsize <= minused) newsize <<= 1;
        vector<Ent> old = std::move(table);
        table.assign(newsize, Ent{});
        mask = newsize - 1;
        fill = used;
        for (const Ent& e : old)
            if (e.active) insert_clean(table, mask, e.key, e.hash);
    }
    void add(long key) {
        int64_t hash = hash_of(key);
        size_t i = (size_t)hash & mask, perturb = (size_t)hash;
        long freeslot = -1;
        while (true) {
            size_t probes = (i + kLinear <= mask) ? kLinear : 0;
            size_t e = i;
            for (size_t step = 0; step <= probes; ++step, ++e) {
                Ent& en = table[e];
                if (empty(en)) {
                    if (freeslot >= 0) {
                        table[(size_t)freeslot] = {true, false, key, hash};
                        ++used;
                        return;
                    }
                    en = {true, false, key, hash};
                    ++fill;
                    ++used;
                    if (fill * 5 < mask * 3) return;
                    resize(used > 50000 ? used * 2 : used * 4);
                    return;
                }
                if (en.active && en.hash == hash && en.key == key) return;
                if (en.dummy && freeslot < 0) freeslot = (long)e;
            }
            perturb >>= 5;
            i = (i * 5 + 1 + perturb) & mask;
        }
    }
    void merge(const PySetInt& other) {
        if (other.used == 0) return;
        if ((fill + other.used) * 5 >= mask * 3) resize((used + other.used) * 2);
        if (fill == 0 && mask == other.mask && other.fill == other.used) {
            table = other.table;
            fill = other.fill;
            used = other.used;
            return;
        }
        if (fill == 0) {
            fill = used = other.used;
            for (const Ent& e : other.table)
                if (e.active) insert_clean(table, mask, e.key, e.hash);
            return;
        }
        for (const Ent& e : other.table)
            if (e.active) add(e.key);
    }
    void discard(long key) {
        for (Ent& e : table)
            if (e.active && e.key == key) {
                e.active = false;
                e.dummy = true;
                --used;
                return;
            }
    }
    vector<long> items() const {
        vector<long> v;
        for (const Ent& e : table)
            if (e.active) v.push_back(e.key);
        return v;
    }
};

}  // namespace

vector<long> special_exponent_order(const vector<long>& num_keys, bool in_num, const vector<long>& den_keys,
                                    bool in_den, long od) {
    PySetInt exps;
    if (in_num) {
        PySetInt s;
        for (long k : num_keys) s.add(k);
        exps.merge(s);
    }
    if (in_den) {
        PySetInt s;
        for (long k : den_keys) s.add(k);
        exps.merge(s);
    }
    PySetInt a, b;
    for (long e : exps.items()) a.add(e - od);
    for (long e : exps.items()) b.add(e);
    PySetInt ns;
    ns.merge(a);
    ns.merge(b);
    ns.discard(0);
    vector<long> v = ns.items();
    std::stable_sort(v.begin(), v.end(), [](long p, long q) { return std::abs(p) < std::abs(q); });
    return v;
}

namespace {

// ---------------------------------------------------------------- special-function kernels (_special_kernels)

ExprMap<long> special_kernels(Builder& bld, const Expr& F) {
    Tower& T = bld.T;
    const Expr& x = T.x;
    ExprMap<long> bounds;
    auto [num, den] = frac(tg(F));
    auto add_kernel = [&](const Expr& out, const Expr& deriv) {
        if (T.kernels.size() >= E->tb->ksyms.size() - 1) return;
        Kernel k;
        k.kind = KK::Special;
        k.sym = E->tb->ksyms[T.kernels.size()];
        k.deriv = tg(deriv);
        k.orig = out;
        k.out = out;
        Expr s = k.sym;
        T.add(std::move(k));
        bounds[s] = 1;
    };
    auto only_x = [&](const Expr& U) {
        bool hasx = false;
        for (const Expr& s : fsyms(U)) {
            if (!T.symset.count(s)) continue;
            if (s != x) return false;
            hasx = true;
        }
        return hasx;
    };
    size_t nbase = T.kernels.size();
    for (size_t bi = 0; bi < nbase; ++bi) {
        Kernel* k = &T.kernels[bi];
        if (k->kind != KK::Exp) continue;
        vector<long> nk, dk;
        bool in_num = infs(num, k->sym), in_den = infs(den, k->sym);
        if (in_num)
            for (auto& [key, v] : coefficients(num, {k->sym})) nk.push_back(key[0]);
        if (in_den)
            for (auto& [key, v] : coefficients(den, {k->sym})) dk.push_back(key[0]);
        long od = in_den ? ord(den, k->sym) : 0;
        vector<long> ns = special_exponent_order(nk, in_num, dk, in_den, od);
        if (ns.size() > 4) ns.resize(4);
        Expr U = k->arg, Uo = T.back(U), dU = T.D(U);
        for (long n : ns) {
            add_kernel(fcall(Builtin::ExpIntegralEi, {mul(N(n), Uo)}), div(mul(dU, P(T.kernels[bi].sym, n)), U));
            k = &T.kernels[bi];
            Laurent cs = only_x(U) ? laurent(U, x) : Laurent{};
            bool ok = !cs.empty() && lmax(cs) == 2 && cs.begin()->first >= 0;
            if (ok)
                for (auto& [kk, c] : cs) ok = ok && T.is_const(c);
            if (ok) {
                Expr A = tg(mul(N(n), cs.at(2)));
                Expr Bv = tg(div(mul(N(n), lget(cs, 1)), mul(N(2), A)));
                Expr C = tg(sub(mul(N(n), lget(cs, 0)), mul(A, P(Bv, 2))));
                auto av = numv(A);
                if (av && !av->is_zero()) {
                    Expr s = nsgn(*av) < 0 ? fsqrt(neg(A)) : fsqrt(A);
                    Expr v = mul(s, wolfsymb::add(x, Bv));
                    Expr fn = fcall(nsgn(*av) < 0 ? Builtin::Erf : Builtin::Erfi, {v});
                    add_kernel(mul(div(mul(fsqrt(constant(E->c, ConstantId::Pi)), fexp(C)), mul(N(2), s)), fn),
                               P(T.kernels[bi].sym, n));
                    k = &T.kernels[bi];
                }
            }
        }
        k = &T.kernels[bi];
        if (k->hyp) {
            Expr sk = k->sym;
            add_kernel(fcall(Builtin::SinhIntegral, {Uo}), div(mul(div(sub(sk, div(N(1), sk)), N(2)), dU), U));
            add_kernel(fcall(Builtin::CoshIntegral, {Uo}), div(mul(div(wolfsymb::add(sk, div(N(1), sk)), N(2)), dU), U));
        }
    }
    for (size_t bi = 0; bi < nbase; ++bi) {
        if (T.kernels[bi].kind != KK::Tan) continue;
        Expr w_o = T.kernels[bi].unit_w, W = T.kernels[bi].unit_U;
        Expr dW = T.D(W);
        std::set<long> nss = T.kernels[bi].ns.empty() ? std::set<long>{1} : T.kernels[bi].ns;
        for (long n : nss) {
            auto [s, c] = bld.sin_cos(T.kernels[bi], n);
            add_kernel(fcall(Builtin::SinIntegral, {mul(N(n), w_o)}), div(mul(s, dW), W));
            add_kernel(fcall(Builtin::CosIntegral, {mul(N(n), w_o)}), div(mul(c, dW), W));
            Laurent cs = only_x(W) ? laurent(W, x) : Laurent{};
            if (cs.size() == 1 && cs.count(2)) {
                auto v2 = numv(cs.at(2));
                if (v2 && nsgn(Num(n) * *v2) > 0) {
                    Expr a = tg(mul(N(n), cs.at(2)));
                    Expr r = div(fsqrt(mul(N(2), a)), fsqrt(constant(E->c, ConstantId::Pi)));
                    add_kernel(div(fcall(Builtin::FresnelS, {mul(r, x)}), r), s);
                    add_kernel(div(fcall(Builtin::FresnelC, {mul(r, x)}), r), c);
                }
            }
        }
    }
    vector<size_t> exp_base;
    for (size_t bi = 0; bi < nbase; ++bi)
        if (T.kernels[bi].kind == KK::Exp) exp_base.push_back(bi);
    struct LinIn {
        Expr y, g1, g0;
    };
    auto linear_in = [&](const Expr& p) -> optional<LinIn> {
        vector<Expr> ys{x};
        for (size_t bi : exp_base) ys.push_back(T.kernels[bi].sym);
        for (const Expr& y : ys) {
            if (!infs(p, y)) continue;
            Laurent cs = laurent(p, y);
            bool ok = cs.count(1) > 0;
            for (auto& [kk, c] : cs) ok = ok && (kk == 0 || kk == 1) && T.is_const(c);
            if (ok)
                for (const Expr& s : fsyms(p))
                    if (T.symset.count(s) && s != y) ok = false;
            if (ok) return LinIn{y, cs.at(1), lget(cs, 0)};
        }
        return std::nullopt;
    };
    auto dy_over_y = [&](const Expr& y) { return tg(div(T.D(y), y)); };
    vector<pair<Expr, LinIn>> lin_facs;
    for (auto& [p, e] : factor_list(den).second) {
        if (T.is_const(p)) continue;
        auto li = linear_in(p);
        if (!li) continue;
        if (p.kind() == Kind::Symbol && T.symset.count(p) && p != x) continue;
        lin_facs.push_back({p, *li});
    }
    vector<size_t> logk;
    for (size_t bi = 0; bi < nbase; ++bi)
        if (T.kernels[bi].kind == KK::Log) logk.push_back(bi);
    for (auto& [p, li] : lin_facs) {
        bool skip = false;
        for (size_t bi : logk)
            if (T.is_const(tg(div(p, T.kernels[bi].arg)))) skip = true;
        if (skip) continue;
        Expr pp = p;
        Kernel& k = bld.new_kernel(KK::Log, pp, [&](const Expr&) { return div(T.D(pp), pp); }, flog(T.back(pp)));
        k.has_group = true;
        k.group = {{pp, 1}};
        bounds[k.sym] = 1;
        logk.push_back(T.kernels.size() - 1);
    }
    for (size_t li_ = 0; li_ < logk.size(); ++li_) {
        size_t bi = logk[li_];
        Expr th = T.kernels[bi].sym, karg = T.kernels[bi].arg;
        if (infs(den, th)) {
            add_kernel(fcall(Builtin::LogIntegral, {T.back(karg)}), div(T.D(karg), th));
            for (long n : {2L, 3L, 4L})
                add_kernel(fcall(Builtin::ExpIntegralEi, {mul(N(n), T.back(th))}),
                           div(mul(P(karg, n - 1), T.D(karg)), th));
        }
        auto li = linear_in(karg);
        if (!li) continue;
        Expr y = li->y, al = li->g1, be = li->g0;
        if (be != ZERO()) {
            Expr lb = be != ONE() ? flog(be) : ZERO();
            add_kernel(fcall(Builtin::PolyLog, {N(2), tg(div(mul(neg(al), T.back(y)), be))}),
                       mul(neg(sub(th, lb)), dy_over_y(y)));
        }
        for (auto& [p, l2] : lin_facs) {
            if (l2.y != y) continue;
            Expr y0 = tg(div(neg(l2.g0), l2.g1));
            Expr v0 = tg(wolfsymb::add(mul(al, y0), be));
            auto vv = numv(v0);
            if (!vv || nsgn(*vv) <= 0) continue;
            Expr lv = v0 != ONE() ? flog(v0) : ZERO();
            add_kernel(fcall(Builtin::PolyLog, {N(2), tg(sub(N(1), div(T.back(karg), v0)))}),
                       div(mul(sub(th, lv), T.D(karg)), sub(v0, karg)));
        }
    }
    return bounds;
}

}  // namespace

// ---------------------------------------------------------------- drivers

RischOutcome risch_integrate(const Expr& f, const Expr& x, double seconds, const std::string& projection) {
    EnvScope scope(f.ctx(), seconds, projection);
    Expr F;
    std::unique_ptr<Builder> b;
    try {
        b = build(f, x, false, F);
    } catch (Unsupported& e) {
        return {"undecided", Expr(), "outside the transcendental case (" + e.msg + ")"};
    }
    if (!b) throw PyInternalError("'NoneType' object has no attribute 'T'");
    Risch R(b->T);
    pair<Expr, Logs> GL;
    try {
        GL = R.integrate(F, (int)b->T.kernels.size());
    } catch (NonElem& e) {
        if (!b->T.const_ok) return {"undecided", Expr(), "algebraic constants (" + e.msg + ")"};
        string proof = e.msg, zs = str(E->Zs);
        for (size_t pos = proof.find(zs); pos != string::npos; pos = proof.find(zs, pos + 1))
            proof.replace(pos, zs.size(), "z");
        vector<string> params;
        for (const Expr& s : fsyms(f))
            if (s != x) params.push_back(str(s));
        std::sort(params.begin(), params.end());
        if (!params.empty()) {
            proof += " (for generic values of ";
            for (size_t i = 0; i < params.size(); ++i) proof += (i ? ", " : "") + params[i];
            proof += ")";
        }
        return {"nonelementary", Expr(), proof};
    } catch (Undecided& e) {
        return {"undecided", Expr(), e.msg};
    } catch (const OperationAborted&) {
        throw;
    } catch (const Error& e) {
        return {"undecided", Expr(), string("internal: ") + e.what()};
    } catch (const PyZeroDivisionError& e) {
        return {"undecided", Expr(), string("internal: ") + e.what()};
    } catch (const PyValueError& e) {
        return {"undecided", Expr(), string("internal: ") + e.what()};
    }
    Expr ans = GL.first;
    if (!GL.second.empty()) {
        vector<Expr> terms;
        for (const Log& l : GL.second) terms.push_back(R.log_expr(l));
        ans = add(GL.first, add(E->c, terms));
    }
    return {"elementary", b->T.back(ans), ""};
}

NormanOutcome risch_norman(const Expr& f, const Expr& x, bool special, double seconds, long max_unknowns,
                           const std::string& projection) {
    EnvScope scope(f.ctx(), seconds, projection);
    NormanOutcome out;
    Expr F;
    std::unique_ptr<Builder> b;
    try {
        b = build_rn(f, x, F);
    } catch (Unsupported&) {
        return out;
    } catch (Rebase&) {
        return out;
    }
    ExprMap<long> bounds;
    if (special) {
        try {
            bounds = special_kernels(*b, F);
        } catch (Unsupported&) {
            return out;
        } catch (const OperationAborted&) {
            throw;
        } catch (const Error&) {
            return out;
        }
    }
    optional<Expr> G;
    try {
        G = rn_solve(b->T, F, bounds, max_unknowns);
    } catch (const OperationAborted&) {
        throw;
    } catch (const Error&) {
        return out;
    } catch (const PyZeroDivisionError&) {
        return out;
    } catch (const PyValueError&) {
        return out;
    }
    if (!G) return out;
    out.found = true;
    out.value = b->T.back(*G);
    for (const Kernel& k : b->T.kernels) out.has_tan = out.has_tan || k.kind == KK::Tan;
    return out;
}

}  // namespace wolfsymb::risch
