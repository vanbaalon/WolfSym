#include "polylog/rules.hpp"
#include "expr/traits.hpp"

#include <cstdlib>

#include "polylog/polylog.hpp"

namespace wolfsymb {

bool polylog_indices(const std::vector<Expr>& args, size_t first, std::vector<int>& out) {
    out.clear();
    for (size_t i = first; i < args.size(); ++i) {
        const Expr& s = args[i];
        if (!is_integer_number(s) || !num_of(s).fits_si() || std::labs(num_of(s).get_si()) > (1L << 20)) return false;
        out.push_back((int)num_of(s).get_si());
    }
    return true;
}

namespace {

Expr fn(Context* ctx, Builtin b, const Expr& x) { return call(ctx->builtin(b), {x}, ctx); }

Expr factorial_inv(Context* ctx, size_t n) {
    Num f(1);
    for (size_t k = 2; k <= n; ++k) f *= Num((long)k);
    return number(ctx, Num(1) / f);
}

Expr log_power(Context* ctx, const Expr& x, size_t n) {  // log(x)^n / n!
    return mul(factorial_inv(ctx, n), pow_si(fn(ctx, Builtin::Log, x), (long)n));
}

Expr mzv_of(Context* ctx, const polylog::SignedWord& s) {
    std::vector<Expr> a;
    for (int x : s) a.push_back(integer(ctx, x));
    return call(ctx->function("mzv", -1), a, ctx);
}

Expr hpl_call(Context* ctx, const Head* head, const Expr& x, const std::vector<int>& a) {
    std::vector<Expr> args{x};
    for (int c : a) args.push_back(integer(ctx, c));
    return call(head, args, ctx);
}

// H(a; 1) in MZVs and Euler sums, or empty if a zero-free word of the
// expansion diverges. Trailing zeros: the log(1)^i terms vanish, so
// H(u c 0^m; 1) = (-1)^m sum_{v in u ⧢ 0^m} H(v c; 1); and H(v; 1) =
// (-1)^{#(-1 in v)} ζ(s) with σ_1 = b_1, σ_j = b_{j-1} b_j (polylog::letters_to_mzv).
Expr hpl_at_one(Context* ctx, const std::vector<int>& a) {
    auto ex = polylog::remove_trailing_zeros(a);
    std::vector<Expr> parts;
    for (auto& [v, c] : ex[0]) {
        if (v[0] == 1) return Expr();
        polylog::SignedWord s;
        int sign;
        polylog::letters_to_mzv(v, s, sign);
        long minus = 0;
        for (int x : v) minus += x == -1;
        parts.push_back(mul(integer(ctx, minus % 2 ? -c : c), mzv_of(ctx, s)));
    }
    return add(ctx, parts);
}

Expr hpl_l0(Context* ctx, const Head* head, const std::vector<Expr>& args) {
    if (args.size() == 1) return ctx->one();
    std::vector<int> m;
    if (!polylog_indices(args, 1, m)) return Expr();
    std::vector<int> a = polylog::hpl_a_notation(m);  // throws for mixed notation
    if (a != m) return hpl_call(ctx, head, args[0], a);  // canonical: a-notation
    const Expr& x = args[0];
    size_t n = a.size();
    bool all_zero = true;
    for (int c : a) all_zero = all_zero && c == 0;
    if (is_zero(x)) return all_zero ? Expr() : ctx->zero();
    if (all_zero) return log_power(ctx, x, n);  // H(0^n; x) = log(x)^n / n!
    if (n == 1) {
        if (is_number(x) && num_of(x) == Num(a[0])) return Expr();  // log 0: divergent
        if (a[0] == -1) return fn(ctx, Builtin::Log, add(ctx->one(), x));  // log(1 + x)
        // H(1; x) = -log(1 - x); on the cut x > 1 the value is read at x + i0.
        if (is_number(x) && num_of(x).is_real() && num_of(x).compare(Num(1)) > 0)
            return add(neg(fn(ctx, Builtin::Log, sub(x, ctx->one()))), mul(imaginary_unit(ctx), constant(ctx, ConstantId::Pi)));
        return neg(fn(ctx, Builtin::Log, sub(ctx->one(), x)));
    }
    if (is_number(x) && num_of(x).is_one()) {
        Expr v = hpl_at_one(ctx, a);
        if (v) return v;
    }
    if (is_number(x) && num_of(x).is_minus_one() && a.back() != 0) {
        // H(a; -1) = (-1)^{#nonzero} H(-a; 1) for words without trailing zeros.
        std::vector<int> b;
        long nz = 0;
        for (int c : a) { b.push_back(-c); nz += c != 0; }
        Expr v = hpl_at_one(ctx, b);
        if (v) return nz % 2 ? neg(v) : v;
    }
    return Expr();
}

Expr mpl_l0(Context* ctx, const Head* head, const std::vector<Expr>& args) {
    if (args.size() == 1) return ctx->one();
    const Expr& y = args[0];
    bool numbers = true, all_zero = true, hpl_letters = true;
    for (size_t i = 1; i < args.size(); ++i) {
        const Expr& a = args[i];
        if (!is_number(a)) { numbers = false; break; }
        const Num& v = num_of(a);
        all_zero = all_zero && v.is_zero();
        hpl_letters = hpl_letters && (v.is_zero() || v.is_one() || v.is_minus_one());
    }
    if (!numbers) return Expr();
    if (is_zero(y)) return all_zero ? Expr() : ctx->zero();
    if (all_zero) return log_power(ctx, y, args.size() - 1);
    if (hpl_letters) {  // G(a; y) = (-1)^{#(a_j = 1)} H(a; y)
        std::vector<int> a;
        long ones = 0;
        for (size_t i = 1; i < args.size(); ++i) {
            a.push_back((int)num_of(args[i]).get_si());
            ones += a.back() == 1;
        }
        Expr h = hpl_call(ctx, ctx->function("hpl", -1), y, a);
        return ones % 2 ? neg(h) : h;
    }
    return Expr();
}

}  // namespace

Expr polylog_l0(Context* ctx, const Head* head, const std::vector<Expr>& args) {
    if (head->special == Special::HPL) return hpl_l0(ctx, head, args);
    if (head->special == Special::MPL) return mpl_l0(ctx, head, args);
    return Expr();
}

Expr polylog_partial(const CallNode& c, size_t k, Context* ctx) {
    const auto& args = c.args;
    if (c.head->special == Special::HPL) {
        std::vector<int> a;
        if (k != 0 || !polylog_indices(args, 1, a))
            throw UnsupportedDomainError("diff: the indices of 'hpl' are integer constants");
        // d/dx H(m, w; x) = f_m(x) H(w; x),  f_0 = 1/x, f_1 = 1/(1 - x), f_-1 = 1/(1 + x).
        const Expr& x = args[0];
        Expr f = a[0] == 0 ? pow_si(x, -1) : a[0] == 1 ? pow_si(sub(ctx->one(), x), -1) : pow_si(add(ctx->one(), x), -1);
        std::vector<int> rest(a.begin() + 1, a.end());
        return mul(f, hpl_call(ctx, c.head, x, rest));
    }
    // mpl: dG(a_1..a_n; a_0) = sum_j G(..., â_j, ...) [dlog(a_{j-1} - a_j) - dlog(a_{j+1} - a_j)],
    // a_0 = y, a_{n+1} = 0; terms with a structurally zero difference are dropped
    // (they cancel between equal letters, which have equal derivatives).
    size_t n = args.size() - 1;
    auto letter = [&](size_t i) -> Expr { return i == n + 1 ? ctx->zero() : args[i]; };
    auto without = [&](size_t j) {
        std::vector<Expr> b;
        for (size_t i = 0; i < args.size(); ++i)
            if (i != j) b.push_back(args[i]);
        return call(c.head, b, ctx);
    };
    auto inv = [&](const Expr& d) -> Expr { return is_zero(d) ? Expr() : pow_si(d, -1); };
    std::vector<Expr> parts;
    auto put = [&](size_t j, const Expr& coeff) {
        if (coeff) parts.push_back(mul(coeff, without(j)));
    };
    if (k == 0) {
        Expr d = inv(sub(args[0], args[1]));
        if (!d) throw UnsupportedDomainError("diff: G(y, ...; y) diverges");
        put(1, d);
        return add(ctx, parts);
    }
    // j = k: -1/(a_{k-1} - a_k) + 1/(a_{k+1} - a_k)
    std::vector<Expr> ck;
    if (Expr d = inv(sub(letter(k - 1), letter(k)))) ck.push_back(neg(d));
    if (Expr d = inv(sub(letter(k + 1), letter(k)))) ck.push_back(d);
    if (!ck.empty()) put(k, add(ctx, ck));
    if (k + 1 <= n) put(k + 1, inv(sub(letter(k), letter(k + 1))));      // dlog(a_k - a_{k+1})
    if (k >= 2) {
        Expr d = inv(sub(letter(k), letter(k - 1)));                       // -dlog(a_k - a_{k-1})
        if (d) put(k - 1, neg(d));
    }
    return add(ctx, parts);
}

void register_polylog_head_traits() {
    HeadTraits t;
    t.l0 = polylog_l0;
    t.partial = polylog_partial;
    register_head_traits(Special::HPL, t);
    register_head_traits(Special::MPL, t);
}

}  // namespace wolfsymb
