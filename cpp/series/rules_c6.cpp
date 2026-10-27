// Series rules of track C6 (core plan): polylogarithms at 0, 1 and infinity, the logarithmic
// asymptotics of the inverse hyperbolic functions at infinity, atanh/acoth at +-1, and LogGamma
// (Stirling). Dispatched from Engine::build_call through build_c6; new heads add a case here
// (or a case of their own file with the same hook) and return nullptr when the call is not theirs.
#include "series/engine.hpp"
#include "numeric/eval.hpp"

namespace wolfsymb::series_detail {

namespace {

Num bernoulli_num(long m) {  // B_m with B_1 = -1/2
    fmpq_t b;
    fmpq_init(b);
    arith_bernoulli_number(b, (ulong)m);
    Num v(b, Num(0).im());
    fmpq_clear(b);
    return v;
}

// zeta at an integer: rational for m <= 0, the head zeta(m) otherwise (m = 1 is not allowed).
Expr zeta_int(Context* c, long m) {
    if (m <= 0) {
        long k = -m;  // zeta(-k) = (-1)^k B_{k+1} / (k+1)
        Num v = bernoulli_num(k + 1) / Num(k + 1);
        if (k % 2) v = -v;
        return number(c, v);
    }
    return call(c->builtin(Builtin::Zeta), {integer(c, m)}, c);
}

bool name_is(const Head* h, std::initializer_list<const char*> names) {
    for (const char* n : names)
        if (h->name == n) return true;
    return false;
}

}  // namespace

template <class R>
typename Engine<R>::NodeP Engine<R>::build_c6(const Expr& e) {
    auto& cn = as<CallNode>(e);
    const Head* h = cn.head;
    if (h->is_derivative()) return nullptr;
    auto B = [&](Builtin b) { return ctx->builtin(b); };
    Context* c = ctx;
    Expr pi = wolfsymb::constant(c, ConstantId::Pi);

    // Sign (+1/-1) of a real leading coefficient of a node that tends to infinity, as the sign of the
    // function value near the point (negative on the left of a finite point for odd valuations).
    auto lead_sign = [&](NodeP a, long va, const char* what) -> int {
        Expr lead = r.to_expr(a->at(va));
        int s = 0;
        if (is_number(lead) && num_of(lead).is_real()) {
            s = num_of(lead).is_positive_real() ? 1 : -1;
        } else if (free_symbols(lead).empty()) {
            acb_t z;
            acb_init(z);
            evaluate_acb(z, lead, 15);
            bool real = is_known_real(lead) || arb_is_zero(acb_imagref(z));
            if (real && arb_is_positive(acb_realref(z))) s = 1;
            if (real && arb_is_negative(acb_realref(z))) s = -1;
            acb_clear(z);
        }
        if (s == 0)
            throw UnsupportedDomainError(std::string("series: ") + what +
                                         " of a singular argument needs a real leading coefficient of known sign");
        if (left()) {
            if (den != 1) throw UnsupportedDomainError(std::string("series: ") + what + " with a fractional power from the left");
            if (va % 2 != 0) s = -s;
        }
        return s;
    };
    auto sum2 = [&](NodeP x, T cx, NodeP y, T cy) {
        return make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{x, cx}, {y, cy}}, r.zero());
    };

    // ------------------------------------------------------------ asinh, acosh, atanh, acoth
    if (h->builtin == Builtin::ASinh || h->builtin == Builtin::ACosh || h->builtin == Builtin::ATanh ||
        name_is(h, {"ArcCoth", "arcCoth", "acoth"})) {
        bool coth = h->builtin == Builtin::None;
        Builtin b = coth ? Builtin::ATanh : h->builtin;
        if (coth) {
            // acoth(z) = atanh(1/z)
            return build(call(B(Builtin::ATanh), {pow(cn.args[0], c->minus_one())}, c));
        }
        NodeP a = build(cn.args[0]);
        if (infinite(a)) {
            long va = a->valuation();
            int s = lead_sign(a, va, "an inverse hyperbolic function");
            if (b == Builtin::ATanh) {
                // atanh(a) = atanh(1/a) - s i pi / 2: the principal value (log(1+a) - log(1-a))/2 on the cut, as the numerics
                NodeP inner = build(call(B(Builtin::ATanh), {pow(cn.args[0], c->minus_one())}, c));
                Expr shift = mul(c, {integer(c, -s), imaginary_unit(c), pi, c->half()});
                return add_const(inner, r.from_expr(shift));
            }
            // |a| large: log(2|a|) + log((1 + sqrt(1 +- w^2)) / 2), w = 1/|a|; asinh is odd, acosh(-z) = i pi + acosh(z)
            NodeP pos = s > 0 ? a : scaled(a, r.neg(r.one()));
            NodeP w2 = times(inverse(pos), inverse(pos));
            NodeP sq = power(add_const(scaled(w2, b == Builtin::ASinh ? r.one() : r.neg(r.one())), r.one()), c->half());
            NodeP half_sum = scaled(add_const(sq, r.one()), r.from_num(Num(1, 2)));
            NodeP lg = sum2(log_of(scaled(pos, r.from_num(Num(2)))), r.one(), log_of(half_sum), r.one());
            if (b == Builtin::ASinh) return s > 0 ? lg : scaled(lg, r.neg(r.one()));
            if (s > 0) return lg;
            int cs = cut_side(a, va);
            return add_const(lg, r.from_expr(mul(c, {integer(c, cs), imaginary_unit(c), pi})));
        }
        if (b == Builtin::ATanh && a->pre == c->one()) {
            // atanh at +-1: (log(1 + a) - log(1 - a)) / 2 (the generic Taylor rule would start from atanh(+-1))
            T a0 = a->at(0);
            Expr a0e = r.to_expr(a0);
            if (is_number(a0e) && (num_of(a0e) == Num(1) || num_of(a0e) == Num(-1))) {
                NodeP lp = log_of(add_const(a, r.one())), lm = log_of(add_const(scaled(a, r.neg(r.one())), r.one()));
                return sum2(lp, r.from_num(Num(1, 2)), lm, r.from_num(Num(-1, 2)));
            }
        }
        return nullptr;
    }

    // ------------------------------------------------------------ LogGamma
    if (name_is(h, {"LogGamma", "logGamma", "loggamma"}) && cn.args.size() == 1) {
        NodeP a = build(cn.args[0]);
        if (infinite(a)) {
            // (a - 1/2) log a - a + log(2 pi)/2 + sum B_2k / (2k (2k-1)) a^-(2k-1), for Re a -> +oo
            int s = lead_sign(a, a->valuation(), "log Gamma");
            if (s < 0) throw UnsupportedDomainError("series: log Gamma towards the negative real axis has poles (reflection formula)");
            NodeP w = inverse(a);
            NodeP rest = compose(w, [c](long k) { return stirling_coeff(c, k); });
            NodeP la = times(add_const(a, r.from_num(Num(-1, 2))), log_of(a));
            Expr half_log = mul(c->half(), call(B(Builtin::Log), {mul(integer(c, 2), pi)}, c));
            return make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{la, r.one()}, {a, r.neg(r.one())}, {rest, r.one()}},
                                    r.from_expr(half_log));
        }
        T a0t = regular_constant(a, "log Gamma");
        Expr a0 = r.to_expr(a0t);
        if (is_integer_number(a0) && !num_of(a0).is_positive_real())
            throw UnsupportedDomainError("series: log Gamma at a pole");
        if (!(is_number(a0) && num_of(a0).is_real() && num_of(a0).is_positive_real()))
            throw UnsupportedDomainError("series: log Gamma away from a positive real point (branch of log Gamma)");
        return compose(a, [c, a0, h](long k) -> Expr {
            if (k == 0) {
                if (is_integer_number(a0) && num_of(a0).fits_si())  // log((n-1)!)
                    return call(c->builtin(Builtin::Log), {number(c, factorial(num_of(a0).get_si() - 1))}, c);
                return call(c->builtin(Builtin::Log), {call(c->builtin(Builtin::Gamma), {a0}, c)}, c);
            }
            return mul(polygamma_value(c, k - 1, a0), number(c, Num(1) / factorial(k)));
        });
    }

    // ------------------------------------------------------------ polylogarithm
    if (h->builtin == Builtin::PolyLog && cn.args.size() == 2) {
        if (depends(cn.args[0])) throw UnsupportedDomainError("series: the order of a polylogarithm must not depend on the variable");
        const Expr& s_e = cn.args[0];
        bool int_order = is_integer_number(s_e) && num_of(s_e).fits_si();
        long n = int_order ? num_of(s_e).get_si() : 0;
        NodeP a = build(cn.args[1]);
        if (infinite(a)) {
            if (!int_order) throw UnsupportedDomainError("series: a polylogarithm of non-integer order at infinity is not supported");
            // Li_n(z) + (-1)^n Li_n(1/z) = -(2 pi i)^n / n! B_n(1/2 + log(-z) / (2 pi i)), n >= 0;
            // Li_n(z) + (-1)^n Li_n(1/z) = 0 for n < 0.
            NodeP inv = build(call(B(Builtin::PolyLog), {s_e, pow(cn.args[1], c->minus_one())}, c));
            T sgn = r.from_num(Num(n % 2 ? 1 : -1));  // -(-1)^n
            NodeP res = scaled(inv, sgn);
            if (n >= 0) {
                NodeP ell = log_of(scaled(a, r.neg(r.one())));
                Expr two_pi_i = mul(c, {integer(c, 2), imaginary_unit(c), pi});
                // sum_j ell^j (2 pi i)^(n-j) B_{n-j}(1/2) / ((n-j)! j!), B_m(1/2) = (2^(1-m) - 1) B_m
                auto coef = [&](long j) -> Expr {
                    long m = n - j;
                    Num bm = (Num(2).pow_si(1 - m) - Num(1)) * bernoulli_num(m);
                    return mul(number(c, bm / (factorial(m) * factorial(j))), pow_si(two_pi_i, m));
                };
                NodeP poly = constant(r.from_expr(coef(n)));
                for (long j = n - 1; j >= 0; --j) poly = add_const(times(poly, ell), r.from_expr(coef(j)));
                res = sum2(res, r.one(), poly, r.neg(r.one()));
            }
            return res;
        }
        Expr a0 = r.to_expr(regular_constant(a, "a polylogarithm"));
        if (is_zero(a0)) {
            // sum_{k >= 1} z^k / k^s
            return compose(a, [c, s_e](long k) -> Expr {
                if (k == 0) return c->zero();
                return pow(integer(c, k), neg(s_e));
            });
        }
        if (int_order && is_number(a0) && num_of(a0) == Num(1)) {
            // Li_n(e^mu) = mu^(n-1)/(n-1)! (H_{n-1} - log(-mu)) + sum_{k != n-1} zeta(n-k) mu^k / k!, n >= 1;
            // Li_n(e^mu) = (-n)! (-mu)^(n-1) + sum_k zeta(n-k) mu^k / k!, n <= 0 (DLMF 25.12.12-13)
            NodeP mu = log_of(a);
            NodeP regular = compose(mu, [c, n](long k) -> Expr {
                if (k == n - 1) return c->zero();
                return mul(zeta_int(c, n - k), number(c, Num(1) / factorial(k)));
            });
            if (n <= 0) {
                NodeP sing = scaled(power(scaled(mu, r.neg(r.one())), integer(c, n - 1)), r.from_num(factorial(-n)));
                return sum2(sing, r.one(), regular, r.one());
            }
            Num harmonic(0);
            for (long j = 1; j < n; ++j) harmonic += Num(1) / Num(j);
            NodeP lg = log_of(scaled(mu, r.neg(r.one())));
            NodeP bracket = add_const(scaled(lg, r.neg(r.one())), r.from_num(harmonic));
            NodeP term = n == 1 ? bracket : times(power(mu, integer(c, n - 1)), bracket);
            return sum2(scaled(term, r.from_num(Num(1) / factorial(n - 1))), r.one(), regular, r.one());
        }
        return nullptr;  // other regular points: Taylor coefficients from the derivatives (Li_s' = Li_{s-1}/z)
    }
    return nullptr;
}

template Engine<NumRing>::NodeP Engine<NumRing>::build_c6(const Expr&);
template Engine<ExprRing>::NodeP Engine<ExprRing>::build_c6(const Expr&);
template Engine<RFRing>::NodeP Engine<RFRing>::build_c6(const Expr&);

}  // namespace wolfsymb::series_detail
