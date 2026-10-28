// Zero recognition: the ladder of python/wolfsymb/zerotest.py in C++ (see zerotest.hpp). Every step mirrors the
// Python reference line by line, including the exceptions each step catches, so the verdicts and rung names agree.
#include "zerotest/zerotest.hpp"

#include <flint/ca.h>
#include <flint/fmpq.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <map>
#include <memory>
#include <set>

#include "algebraic/algebraic.hpp"
#include "core/deadline.hpp"
#include "expr/ops.hpp"
#include "numeric/eval.hpp"
#include "numeric/zero_test.hpp"
#include "poly/poly.hpp"
#include "zerotest/cancel.hpp"
#include "zerotest/trig_identity.hpp"

// Python floats: no fused multiply-add, so double sums and products round as CPython's do.
#pragma clang fp contract(off)

namespace wolfsymb::zt {

// ------------------------------------------------------------------------------------------------ CPython's random

PyRandom::PyRandom(uint64_t seed) {
    // random_seed(int): the absolute value as 32-bit words, least significant first; init_by_array
    std::vector<uint32_t> key;
    do {
        key.push_back((uint32_t)(seed & 0xffffffffu));
        seed >>= 32;
    } while (seed);
    const int N = 624;
    mt_[0] = 19650218u;
    for (int i = 1; i < N; ++i) mt_[i] = 1812433253u * (mt_[i - 1] ^ (mt_[i - 1] >> 30)) + (uint32_t)i;
    int i = 1;
    size_t j = 0;
    for (int k = std::max<int>(N, (int)key.size()); k; --k) {
        mt_[i] = (mt_[i] ^ ((mt_[i - 1] ^ (mt_[i - 1] >> 30)) * 1664525u)) + key[j] + (uint32_t)j;
        ++i;
        ++j;
        if (i >= N) { mt_[0] = mt_[N - 1]; i = 1; }
        if (j >= key.size()) j = 0;
    }
    for (int k = N - 1; k; --k) {
        mt_[i] = (mt_[i] ^ ((mt_[i - 1] ^ (mt_[i - 1] >> 30)) * 1566083941u)) - (uint32_t)i;
        ++i;
        if (i >= N) { mt_[0] = mt_[N - 1]; i = 1; }
    }
    mt_[0] = 0x80000000u;
    mti_ = N;
}

uint32_t PyRandom::genrand() {
    const int N = 624, M = 397;
    static const uint32_t mag01[2] = {0x0u, 0x9908b0dfu};
    uint32_t y;
    if (mti_ >= N) {
        int kk = 0;
        for (; kk < N - M; ++kk) {
            y = (mt_[kk] & 0x80000000u) | (mt_[kk + 1] & 0x7fffffffu);
            mt_[kk] = mt_[kk + M] ^ (y >> 1) ^ mag01[y & 1u];
        }
        for (; kk < N - 1; ++kk) {
            y = (mt_[kk] & 0x80000000u) | (mt_[kk + 1] & 0x7fffffffu);
            mt_[kk] = mt_[kk + (M - N)] ^ (y >> 1) ^ mag01[y & 1u];
        }
        y = (mt_[N - 1] & 0x80000000u) | (mt_[0] & 0x7fffffffu);
        mt_[N - 1] = mt_[M - 1] ^ (y >> 1) ^ mag01[y & 1u];
        mti_ = 0;
    }
    y = mt_[mti_++];
    y ^= (y >> 11);
    y ^= (y << 7) & 0x9d2c5680u;
    y ^= (y << 15) & 0xefc60000u;
    y ^= (y >> 18);
    return y;
}

uint64_t PyRandom::getrandbits(int k) { return genrand() >> (32 - k); }

uint64_t PyRandom::randbelow(uint64_t n) {
    int k = 0;
    for (uint64_t t = n; t; t >>= 1) ++k;
    if (k > 32) throw Fallback("randbelow beyond 32 bits");
    uint64_t r = getrandbits(k);
    while (r >= n) r = getrandbits(k);
    return r;
}

// ------------------------------------------------------------------------------------------------ helpers

namespace {

Context* dctx() { return Context::default_context(); }

// api.time_limit(seconds) around a call: the same deadline arithmetic as the Python context manager.
class TimeLimit {
public:
    explicit TimeLimit(double seconds) : previous_(deadline_remaining()), started_(Clock::now()) {
        double limit = previous_ < 0 ? seconds : std::min(seconds, previous_);
        set_deadline(limit);
    }
    ~TimeLimit() {
        if (previous_ < 0) {
            clear_deadline();
        } else {
            double used = std::chrono::duration<double>(Clock::now() - started_).count();
            set_deadline(std::max(previous_ - used, 1e-9));
        }
    }
    TimeLimit(const TimeLimit&) = delete;

private:
    double previous_;
    Clock::time_point started_;
};

bool ball_excludes_zero(const BallDoubles& b) {
    return std::max(std::fabs(b.real_d), std::fabs(b.imag_d)) > 2 * b.radius && (b.real_d != 0 || b.imag_d != 0);
}

bool has_trig(const Expr& e) {
    static const std::set<std::string> names = {"sin", "cos", "tan", "sinh", "cosh", "tanh", "exp",
                                                "sec", "csc", "cot", "sech", "csch", "coth"};
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr x = stack.back();
        stack.pop_back();
        if (!seen.insert(x).second) continue;
        if (is_call(x) && names.count(head_name(x))) return true;
        if (inner_kind(x))
            for (auto& a : pargs(x)) stack.push_back(a);
    }
    return false;
}

long sample(const Expr& s, PyRandom& rng, long span) {
    uint32_t bits = as<SymbolNode>(s).assumptions;
    if (bits & 2) return rng.randint(1, span);
    if (bits & 4) return -rng.randint(1, span);
    if (bits & 8) return rng.randint(0, span);
    long v = rng.randint(-span, span);
    if ((bits & 16) && v == 0) v = 1;
    return v;
}

// api._witness(d, d, 0): a point in the assumption domain where d is provably nonzero.
bool witness(const Expr& d) {
    std::vector<Expr> syms = symbols_by_name(free_symbols(d));
    PyRandom rng(0x5EED);
    Context* c = d.ctx();
    for (int attempt = 0; attempt < 64; ++attempt) {
        long span = 7 + 13 * attempt;
        ExprMap<Expr> point;
        for (auto& s : syms) point[s] = integer(c, sample(s, rng, span));
        Expr a;
        try {
            a = syms.empty() ? d : substitute(d, point);
        } catch (const DivisionByZeroError&) {
            continue;
        }
        if (is_number(a)) {
            if (!num_of(a).is_zero()) return true;
            continue;
        }
        BallDoubles ball;
        try {
            ball = evaluate_arb_doubles(a, 20);
        }
        ZT_CATCH_WS(continue)
        if (ball_excludes_zero(ball)) return true;
    }
    return false;
}

ZeroVerdict ladder(const Expr& d) {
    bool closed = free_symbols(d).empty();
    ZeroVerdict r;
    try {
        r = equivalent_zero(d);
    }
    ZT_CATCH_WS(r = ZeroVerdict{Tri::None, "error"})
    if (r.value != Tri::None) return r;
    if (!closed) return {Tri::None, "undecided"};
    Tri z = algebraic_zero(d);
    if (z != Tri::None) return {z, "algebraic"};
    std::string ca = calcium_zero(d);
    if (ca == "zero") return {Tri::True, "calcium"};
    if (ca == "nonzero") return {Tri::False, "calcium"};
    if (numeric_nonzero(d)) return {Tri::False, "arb enclosure"};
    return {Tri::None, "undecided"};
}

void need_default_context(const Expr& e) {
    if (e.ctx() != dctx()) throw Fallback("context");
}

}  // namespace

std::vector<Expr> symbols_by_name(const std::vector<Expr>& syms) {
    std::vector<Expr> out;
    for (auto& s : syms)
        if (std::find(out.begin(), out.end(), s) == out.end()) out.push_back(s);
    std::stable_sort(out.begin(), out.end(), [](const Expr& a, const Expr& b) {
        return as<SymbolNode>(a).name < as<SymbolNode>(b).name;
    });
    for (size_t i = 1; i < out.size(); ++i)
        if (as<SymbolNode>(out[i]).name == as<SymbolNode>(out[i - 1]).name) throw Fallback("two symbols share a name");
    return out;
}

// ------------------------------------------------------------------------------------------------ the ladder

ZeroVerdict equivalent_zero(const Expr& d) {
    std::optional<bool> zero = is_rational_zero(d);
    bool closed = free_symbols(d).empty();
    if (zero != true && closed) {
        std::optional<bool> z = constant_is_zero(d);
        if (z == true) return {Tri::True, "constant zero test (normalised constants)"};
        if (z == false) return {Tri::False, "constant zero test (ball excludes zero)"};
    } else if (zero != true && constant_is_zero(d) == true) {
        return {Tri::True, "canonical form after normalising constants"};
    }
    if (zero == true) return {Tri::True, "rational canonical form"};
    if (zero == false) {
        if (witness(d)) return {Tri::False, "witness in the assumption domain"};
        return {Tri::None, "no witness found"};
    }
    if (is_zero_expr(together(d))) return {Tri::True, "rational canonical form over atoms"};
    if (has_trig(d) && trig_identity(d) == Tri::True)
        return {Tri::True, "exponential form of the trigonometric functions"};
    if (witness(d)) return {Tri::False, "witness in the assumption domain (ball arithmetic)"};
    return {Tri::None, "undecided"};
}

ZeroVerdict zero_test(const Expr& d, double seconds) {
    if (is_zero_expr(d)) return {Tri::True, "L0"};
    need_default_context(d);
    if (std::isnan(seconds)) return ladder(d);
    try {
        TimeLimit limit(seconds);
        return ladder(d);
    } catch (const TimeBudgetExceeded&) {
        return {Tri::None, "timeout"};
    } catch (const ExpansionBudgetExceeded&) {
        return {Tri::None, "timeout"};
    }
}

bool proved_zero(const Expr& d, double seconds) {
    if (is_zero_expr(d)) return true;
    if (point_nonzero(d)) return false;
    return zero_test(d, seconds).value == Tri::True;
}

// ------------------------------------------------------------------------------------------------ algebraic numbers

namespace {

using algebraic::AlgNum;

std::string fmpz_text(const fmpz_t z) {
    char* s = fmpz_get_str(nullptr, 10, z);
    std::string out(s);
    flint_free(s);
    return out;
}

AlgNum rational_alg(const fmpq* q) {
    return AlgNum::from_rational(fmpz_text(fmpq_numref(q)), fmpz_text(fmpq_denref(q)));
}

// The integer value of a real number node truncated toward zero (Python int(Fraction(...))); Fallback for a non-real
// number (Python raises TypeError there, outside the caught classes) or one beyond a C long.
long trunc_long(const Expr& e) {
    const Num& v = num_of(e);
    if (!v.is_real()) throw Fallback("to_python of a complex number");
    fmpz_t t;
    fmpz_init(t);
    fmpz_tdiv_q(t, fmpq_numref(v.re()), fmpq_denref(v.re()));
    bool fits = fmpz_fits_si(t);
    long out = fits ? fmpz_get_si(t) : 0;
    fmpz_clear(t);
    if (!fits) throw Fallback("integer beyond a C long");
    return out;
}

std::string trunc_text(const Expr& e) {
    const Num& v = num_of(e);
    if (!v.is_real()) throw Fallback("to_python of a complex number");
    fmpz_t t;
    fmpz_init(t);
    fmpz_tdiv_q(t, fmpq_numref(v.re()), fmpq_denref(v.re()));
    std::string out = fmpz_text(t);
    fmpz_clear(t);
    return out;
}

bool is_root_call(const Expr& t) {
    if (!is_call_named(t, "root")) return false;
    auto& args = as<CallNode>(t).args;
    if (args.size() < 3) return false;
    for (auto& a : args)
        if (!is_number(a)) return false;
    return true;
}

AlgNum to_algnum(const Expr& e, long limit, ExprMap<AlgNum>& memo) {
    auto it = memo.find(e);
    if (it != memo.end()) return it->second;
    AlgNum r;
    switch (e.kind()) {
        case Kind::Number: {
            const Num& v = num_of(e);
            r = rational_alg(v.re());
            if (!fmpq_is_zero(v.im())) r = r.add(AlgNum::imaginary_unit().mul(rational_alg(v.im())));
            break;
        }
        case Kind::Add:
        case Kind::Mul: {
            bool first = true;
            for (auto& a : pargs(e)) {
                AlgNum v = to_algnum(a, limit, memo);
                if (first) r = v;
                else r = e.kind() == Kind::Add ? r.add(v, limit) : r.mul(v, limit);
                first = false;
            }
            break;
        }
        case Kind::Pow: {
            const Expr& base = as<PowNode>(e).base;
            const Expr& ex = as<PowNode>(e).exp;
            if (!is_number(ex) || !num_of(ex).is_real())
                throw UnsupportedDomainError("the exponent is not a rational number: not an algebraic number");
            AlgNum b = to_algnum(base, limit, memo);
            const fmpq* q = num_of(ex).re();
            if (!fmpz_fits_si(fmpq_numref(q)) || !fmpz_fits_si(fmpq_denref(q))) throw Fallback("exponent beyond a C long");
            r = b.pow_rational(fmpz_get_si(fmpq_numref(q)), fmpz_get_si(fmpq_denref(q)));
            break;
        }
        default:
            if (is_root_call(e)) {
                auto& args = as<CallNode>(e).args;
                long idx = trunc_long(args[0]);
                std::vector<std::string> cs;
                for (size_t i = 1; i < args.size(); ++i) cs.push_back(trunc_text(args[i]));
                r = AlgNum::from_root(cs, idx);
            } else {
                throw UnsupportedDomainError("not an algebraic number");
            }
    }
    memo.emplace(e, r);
    return r;
}

}  // namespace

Tri algebraic_zero(const Expr& d) {
    try {
        ExprMap<AlgNum> memo;
        AlgNum a = to_algnum(d, 128, memo);
        return a.is_zero() ? Tri::True : Tri::False;
    }
    ZT_CATCH_WS_VALUE(return Tri::None)
}

// ------------------------------------------------------------------------------------------------ Calcium

namespace {

// zerotest._ca_tree as a tree, evaluated in the order of bindings/calcium.cpp.
struct CaNode {
    std::string op;
    Num q;  // for op "q"
    std::vector<std::shared_ptr<CaNode>> kids;
};
using CaRef = std::shared_ptr<CaNode>;

CaRef mk(const std::string& op, std::vector<CaRef> kids = {}) {
    auto n = std::make_shared<CaNode>();
    n->op = op;
    n->kids = std::move(kids);
    return n;
}
CaRef mkq(const Num& q) {
    auto n = mk("q");
    n->q = q;
    return n;
}

CaRef ca_tree(const Expr& e, ExprMap<CaRef>& memo) {
    auto it = memo.find(e);
    if (it != memo.end()) return it->second;
    static const std::set<std::string> funcs = {"exp", "log", "sin", "cos", "tan", "atan", "asin", "acos", "Gamma",
                                                "erf", "abs", "re", "im", "conj", "sqrt"};
    CaRef out;
    switch (e.kind()) {
        case Kind::Number: {
            const Num& v = num_of(e);
            fmpq_t zero;
            fmpq_init(zero);
            Num re(v.re(), zero), im(v.im(), zero);
            fmpq_clear(zero);
            out = mkq(re);
            if (!im.is_zero()) out = mk("add", {out, mk("mul", {mkq(im), mk("i")})});
            break;
        }
        case Kind::Constant:
            out = as<ConstantNode>(e).id == ConstantId::Pi ? mk("pi") : nullptr;
            break;
        case Kind::Add:
        case Kind::Mul: {
            std::vector<CaRef> kids;
            bool ok = true;
            for (auto& a : pargs(e)) {
                CaRef t = ca_tree(a, memo);
                ok = ok && t;
                kids.push_back(t);
            }
            out = ok ? mk(e.kind() == Kind::Add ? "add" : "mul", std::move(kids)) : nullptr;
            break;
        }
        case Kind::Pow: {
            CaRef b = ca_tree(as<PowNode>(e).base, memo), x = ca_tree(as<PowNode>(e).exp, memo);
            out = (b && x) ? mk("pow", {b, x}) : nullptr;
            break;
        }
        case Kind::Call: {
            auto& args = as<CallNode>(e).args;
            const std::string& n = head_name(e);
            if (args.size() != 1) break;
            if (funcs.count(n)) {
                CaRef a = ca_tree(args[0], memo);
                out = a ? mk(n == "Gamma" ? "gamma" : n, {a}) : nullptr;
            } else if (n == "sinh" || n == "cosh" || n == "tanh") {
                CaRef a = ca_tree(args[0], memo);
                if (a) {
                    CaRef m1 = mkq(Num(-1));
                    CaRef p = mk("exp", {a}), m = mk("exp", {mk("mul", {mkq(Num(-1)), a})});
                    CaRef half = mkq(Num(1, 2));
                    CaRef s = mk("mul", {half, mk("add", {p, mk("mul", {m1, m})})});
                    CaRef c = mk("mul", {half, mk("add", {p, m})});
                    out = n == "sinh" ? s : n == "cosh" ? c : mk("mul", {s, mk("pow", {c, mkq(Num(-1))})});
                }
            } else if (n == "sec" || n == "csc" || n == "cot") {
                CaRef a = ca_tree(args[0], memo);
                if (a) {
                    if (n == "sec") out = mk("pow", {mk("cos", {a}), mkq(Num(-1))});
                    else if (n == "csc") out = mk("pow", {mk("sin", {a}), mkq(Num(-1))});
                    else out = mk("mul", {mk("cos", {a}), mk("pow", {mk("sin", {a}), mkq(Num(-1))})});
                }
            }
            break;
        }
        default:
            break;
    }
    memo[e] = out;
    return out;
}

void ca_eval(ca_t r, const CaNode& t, ca_ctx_t ctx) {
    const std::string& op = t.op;
    if (op == "q") {
        ca_set_fmpq(r, t.q.re(), ctx);
        return;
    }
    if (op == "i") { ca_i(r, ctx); return; }
    if (op == "pi") { ca_pi(r, ctx); return; }
    if (op == "add" || op == "mul") {
        if (op == "add") ca_zero(r, ctx); else ca_one(r, ctx);
        ca_t a;
        ca_init(a, ctx);
        for (auto& k : t.kids) {
            ca_eval(a, *k, ctx);
            if (op == "add") ca_add(r, r, a, ctx); else ca_mul(r, r, a, ctx);
        }
        ca_clear(a, ctx);
        return;
    }
    ca_t a, b;
    ca_init(a, ctx);
    ca_init(b, ctx);
    ca_eval(a, *t.kids[0], ctx);
    if (op == "pow") {
        ca_eval(b, *t.kids[1], ctx);
        ca_pow(r, a, b, ctx);
    } else if (op == "exp") ca_exp(r, a, ctx);
    else if (op == "log") ca_log(r, a, ctx);
    else if (op == "sin") ca_sin(r, a, ctx);
    else if (op == "cos") ca_cos(r, a, ctx);
    else if (op == "tan") ca_tan(r, a, ctx);
    else if (op == "atan") ca_atan(r, a, ctx);
    else if (op == "asin") ca_asin(r, a, ctx);
    else if (op == "acos") ca_acos(r, a, ctx);
    else if (op == "gamma") ca_gamma(r, a, ctx);
    else if (op == "erf") ca_erf(r, a, ctx);
    else if (op == "sqrt") ca_sqrt(r, a, ctx);
    else if (op == "abs") ca_abs(r, a, ctx);
    else if (op == "re") ca_re(r, a, ctx);
    else if (op == "im") ca_im(r, a, ctx);
    else if (op == "conj") ca_conj(r, a, ctx);
    else {
        ca_clear(a, ctx);
        ca_clear(b, ctx);
        throw UnsupportedDomainError("calcium: unsupported operation " + op);
    }
    ca_clear(a, ctx);
    ca_clear(b, ctx);
}

}  // namespace

std::string calcium_zero(const Expr& d) {
    ExprMap<CaRef> memo;
    CaRef tree = ca_tree(d, memo);
    if (!tree) return "";
    ca_ctx_t ctx;
    ca_ctx_init(ctx);
    ca_ctx_set_option(ctx, CA_OPT_PREC_LIMIT, 4096);
    ca_ctx_set_option(ctx, CA_OPT_QQBAR_DEG_LIMIT, 120);
    ca_t x;
    ca_init(x, ctx);
    std::string out;
    try {
        ca_eval(x, *tree, ctx);
        if (ca_check_is_number(x, ctx) != T_TRUE) {
            out = "undefined";
        } else {
            truth_t z = ca_check_is_zero(x, ctx);
            out = z == T_TRUE ? "zero" : (z == T_FALSE ? "nonzero" : "unknown");
        }
    } catch (const OperationAborted&) {
        ca_clear(x, ctx);
        ca_ctx_clear(ctx);
        throw;
    } catch (const Error&) {
        out = "unknown";
    }
    ca_clear(x, ctx);
    ca_ctx_clear(ctx);
    return out;
}

bool numeric_nonzero(const Expr& d) {
    for (long dg : {30L, 100L, 300L}) {
        BallDoubles ball;
        try {
            ball = evaluate_arb_doubles(d, dg);
        }
        ZT_CATCH_WS_VALUE(return false)
        if (ball_excludes_zero(ball)) return true;
    }
    return false;
}

// ------------------------------------------------------------------------------------------------ point tests

namespace {

const long kGeneric[10][2] = {{37, 53}, {41, 67}, {29, 71}, {43, 59}, {31, 73},
                              {47, 61}, {53, 79}, {59, 83}, {61, 89}, {67, 97}};
const long kGenericInt[10] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31};

thread_local ExprMap<bool> t_nonzero;
thread_local ExprMap<bool> t_nonconstant;

}  // namespace

void clear_caches() {
    clear_cancel_caches();
    t_nonzero.clear();
    t_nonconstant.clear();
}

bool generic_point(const std::vector<Expr>& syms, int shift, ExprMap<Expr>& out) {
    Context* c = dctx();
    for (size_t i = 0; i < syms.size(); ++i) {
        uint32_t bits = as<SymbolNode>(syms[i]).assumptions;
        if (bits & ~63u) return false;
        size_t j = (i + (size_t)shift) % 10;
        long block = (long)(i / 10);
        if (bits & 32) {
            long v = kGenericInt[j] + block;
            out[syms[i]] = integer(c, (bits & 4) ? -v : v);
        } else {
            long p = kGeneric[j][0] + kGeneric[j][1] * block, q = kGeneric[j][1];
            out[syms[i]] = number(c, Num((bits & 4) ? -p : p, (unsigned long)q));
        }
    }
    return true;
}

std::optional<std::tuple<double, double, double>> ball_at(const Expr& d, int shift) {
    std::vector<Expr> syms = symbols_by_name(free_symbols(d));
    ExprMap<Expr> pt;
    if (!syms.empty() && !generic_point(syms, shift, pt)) return std::nullopt;
    BallDoubles v;
    try {
        v = evaluate_arb_doubles(pt.empty() ? d : substitute(d, pt), 15);
    }
    ZT_CATCH_ALL(return std::nullopt)
    if (!v.certified) return std::nullopt;
    double re = v.real_d, im = v.imag_d, rad = v.radius;
    if (!(rad == rad && re == re && im == im) || rad == INFINITY) return std::nullopt;
    return std::make_tuple(re, im, rad);
}

bool point_nonzero(const Expr& d) {
    auto it = t_nonzero.find(d);
    if (it != t_nonzero.end()) return it->second;
    need_default_context(d);
    auto b = ball_at(d, 0);
    bool got = false;
    if (b) {
        auto [re, im, rad] = *b;
        got = std::max(std::fabs(re), std::fabs(im)) > 2 * rad && (re != 0 || im != 0);
    }
    if (t_nonzero.size() > 4096) t_nonzero.clear();
    t_nonzero[d] = got;
    return got;
}

bool point_nonconstant(const Expr& d) {
    auto it = t_nonconstant.find(d);
    if (it != t_nonconstant.end()) return it->second;
    need_default_context(d);
    bool got = false;
    if (!free_symbols(d).empty()) {
        auto a = ball_at(d, 0), b = ball_at(d, 1);
        if (a && b) {
            auto [a0, a1, ar] = *a;
            auto [b0, b1, br] = *b;
            double dr = std::fabs(a0 - b0), di = std::fabs(a1 - b1);
            double mag = std::fabs(a0) + std::fabs(a1) + std::fabs(b0) + std::fabs(b1);
            double bound = 2 * (ar + br);
            double slack = 1e-12 * mag;
            got = std::max(dr, di) > bound + slack;
        }
    }
    if (t_nonconstant.size() > 4096) t_nonconstant.clear();
    t_nonconstant[d] = got;
    return got;
}

// ------------------------------------------------------------------------------------------------ heads

bool head_names(const Expr& e, std::vector<std::string>& out) {
    std::set<std::string> names;
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr x = stack.back();
        stack.pop_back();
        if (!seen.insert(x).second) continue;
        switch (x.kind()) {
            case Kind::Number: case Kind::Constant: case Kind::Symbol: break;
            case Kind::Call: names.insert(head_name(x)); [[fallthrough]];
            case Kind::Add: case Kind::Mul: case Kind::Pow:
                for (auto& a : children(x)) stack.push_back(a);
                break;
            default:
                return false;
        }
    }
    out.assign(names.begin(), names.end());
    return true;
}

bool has_head_in(const Expr& e, std::initializer_list<const char*> want) {
    return any_node(e, [&](const Node* x) {
        if (x->kind != Kind::Call) return false;
        const std::string& n = static_cast<const CallNode*>(x)->head->name;
        for (const char* w : want)
            if (n == w) return true;
        return false;
    });
}

}  // namespace wolfsymb::zt
