// The rules of the series engine for calls: elementary and special functions (exp, log,
// trigonometric and hyperbolic functions, Gamma, polygamma, zeta, eta-functions, HPLs,
// polylogarithms, user functions with known derivatives).
#include "polylog/ssum.hpp"
#include "series/engine.hpp"
#include "hypergeom/heads.hpp"
#include "numeric/eval.hpp"
#include "physics/series.hpp"

namespace wolfsymb::series_detail {

template <class R>
typename Engine<R>::NodeP Engine<R>::build_call(const Expr& e) {
    auto& cn = as<CallNode>(e);
    const Head* h = cn.head;
    auto B = [&](Builtin b) { return ctx->builtin(b); };
    if (NodeP special = physics_series(*this, e)) return special;
    if (NodeP special = build_c6(e)) return special;
    if (h->builtin != Builtin::None && !h->is_derivative()) {
        switch (h->builtin) {
            case Builtin::Exp: {
                NodeP a = build(cn.args[0]);
                if (a->pre != ctx->one()) {
                    // exp of a non-analytic argument (exp(exp(1/x))): the
                    // whole function is the prefactor, times exactly 1.
                    NodeP one = constant(r.one());
                    one->pre = e;
                    return one;
                }
                return exp_of(a);
            }
            case Builtin::Log: return log_of(build(cn.args[0]));
            case Builtin::Sin: return make<TrigNode<R>>(build(cn.args[0]), TrigKind::Sin);
            case Builtin::Cos: return make<TrigNode<R>>(build(cn.args[0]), TrigKind::Cos);
            case Builtin::Sinh: case Builtin::Cosh: {
                NodeP a = build(cn.args[0]);
                if (log_singular_constant(a)) {
                    // sinh(log x) grows like a power of x: go through exp, which
                    // turns exp(q log t) into t^q.
                    T half = r.from_num(Num(1, 2));
                    T sign = r.from_num(Num(h->builtin == Builtin::Sinh ? -1 : 1, 2));
                    std::vector<std::pair<NodeP, T>> parts{{exp_of(a), half},
                                                           {exp_of(scaled(a, r.neg(r.one()))), sign}};
                    return make<SumNode<R>>(parts, r.zero());
                }
                return make<TrigNode<R>>(a, h->builtin == Builtin::Sinh ? TrigKind::Sinh : TrigKind::Cosh);
            }
            case Builtin::Tan: case Builtin::Tanh: {
                NodeP a = build(cn.args[0]);
                bool hyp = h->builtin == Builtin::Tanh;
                if (hyp && log_singular_constant(a)) {
                    // tanh(a) = (e^a - e^-a)/(e^a + e^-a)
                    NodeP ep = exp_of(a), em = exp_of(scaled(a, r.neg(r.one())));
                    NodeP num = make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{ep, r.one()}, {em, r.neg(r.one())}}, r.zero());
                    NodeP den = make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{ep, r.one()}, {em, r.one()}}, r.zero());
                    return times(num, inverse(den));
                }
                NodeP s = make<TrigNode<R>>(a, hyp ? TrigKind::Sinh : TrigKind::Sin);
                NodeP c = make<TrigNode<R>>(a, hyp ? TrigKind::Cosh : TrigKind::Cos);
                return times(s, inverse(c));
            }
            case Builtin::RootSum:
                // a sum over the roots of p with a bound symbol: no series rule (its limits are taken termwise over
                // the roots in wolfsymb.calculus); treating it as an ordinary function would lose the sum
                throw UnsupportedDomainError("series: rootSum depending on the expansion variable is not supported");
            case Builtin::Sec: case Builtin::Csc: case Builtin::Cot: case Builtin::Sech: case Builtin::Csch:
            case Builtin::Coth: {
                // the reciprocal functions through sin, cos (sinh, cosh): sec = 1/cos, cot = cos/sin, ...
                Builtin b = h->builtin;
                bool hyp = b == Builtin::Sech || b == Builtin::Csch || b == Builtin::Coth;
                Builtin s = hyp ? Builtin::Sinh : Builtin::Sin, c = hyp ? Builtin::Cosh : Builtin::Cos;
                Expr x = cn.args[0];
                Expr alt;
                if (b == Builtin::Sec || b == Builtin::Sech) alt = pow(call(B(c), {x}, ctx), ctx->minus_one());
                else if (b == Builtin::Csc || b == Builtin::Csch) alt = pow(call(B(s), {x}, ctx), ctx->minus_one());
                else alt = mul(call(B(c), {x}, ctx), pow(call(B(s), {x}, ctx), ctx->minus_one()));
                return build(alt);
            }
            case Builtin::ATan: case Builtin::ATanh: case Builtin::ASin: case Builtin::ACos:
            case Builtin::ASinh: case Builtin::ACosh: {
                NodeP a = build(cn.args[0]);
                Builtin b = h->builtin;
                if (b == Builtin::ATan && a->pre == ctx->one()) {
                    // atan(a) = +-pi/2 - atan(1/a) when a is singular at the point.
                    long va = a->valuation();
                    if (va < 0) {
                        Expr lead = r.to_expr(a->at(va));
                        bool positive = false;
                        if (is_number(lead) && num_of(lead).is_real()) {
                            positive = num_of(lead).is_positive_real();
                        } else if (free_symbols(lead).empty()) {
                            // a real constant (sqrt(3), pi/2): its sign from a certified ball (exactly real)
                            acb_t z;
                            acb_init(z);
                            evaluate_acb(z, lead, 15);
                            bool real = is_known_real(lead) || arb_is_zero(acb_imagref(z));
                            bool pos = real && arb_is_positive(acb_realref(z)), neg = real && arb_is_negative(acb_realref(z));
                            acb_clear(z);
                            if (!pos && !neg)
                                throw UnsupportedDomainError("series: atan of a singular argument with a leading term of unknown sign");
                            positive = pos;
                        } else {
                            throw UnsupportedDomainError("series: atan of a singular argument with a non-real leading term");
                        }
                        Expr half_pi = mul(ctx->half(), wolfsymb::constant(ctx, ConstantId::Pi));
                        // the sign of a near the point: the leading coefficient times the sign of t^va, which
                        // is negative on the left of a finite point for odd integer valuations (atan(1/x), x < 0)
                        if (left() && den == 1 && (va % 2 != 0)) positive = !positive;
                        if (left() && den != 1)
                            throw UnsupportedDomainError("series: atan of a singular argument with a fractional power from the left");
                        Expr side = positive ? half_pi : neg(half_pi);
                        Expr inner = pow(cn.args[0], ctx->minus_one());
                        return add_const(scaled(build(call(B(Builtin::ATan), {inner}, ctx)), r.neg(r.one())),
                                         r.from_expr(side));
                    }
                }
                T a0 = regular_constant(a, "an inverse trigonometric function", true);
                Expr a0e = r.to_expr(a0);
                if (g_limit_strict) inverse_cut_check(b, a0e, a);
                NodeP sq = times(a, a);
                NodeP integrand;
                Expr minus_half = number(ctx, Num(-1, 2));
                switch (b) {
                    case Builtin::ATan: integrand = inverse(add_const(sq, r.one())); break;
                    case Builtin::ATanh: integrand = inverse(add_const(scaled(sq, r.neg(r.one())), r.one())); break;
                    case Builtin::ASin: case Builtin::ACos:
                        integrand = power(add_const(scaled(sq, r.neg(r.one())), r.one()), minus_half); break;
                    case Builtin::ASinh: integrand = power(add_const(sq, r.one()), minus_half); break;
                    default: integrand = power(add_const(sq, r.neg(r.one())), minus_half); break;  // ACosh
                }
                Builtin base = b == Builtin::ACos ? Builtin::ASin : b;
                T c0 = r.from_expr(call(B(base), {a0e}, ctx));
                NodeP result = integral(times(derivative(a), integrand), c0);
                if (b == Builtin::ACos)  // acos = pi/2 - asin
                    return add_const(scaled(result, r.neg(r.one())),
                                     r.from_expr(mul(ctx->half(), wolfsymb::constant(ctx, ConstantId::Pi))));
                return result;
            }
            case Builtin::SinIntegral: case Builtin::SinhIntegral: case Builtin::CosIntegral:
            case Builtin::CoshIntegral: case Builtin::ExpIntegralEi: case Builtin::LogIntegral: {
                // Exponential-type integrals. At 0: Si, Shi = sum_k (+-1)^((k-1)/2) a^k / (k k!) (k odd);
                // Ci, Chi = gamma + log a + sum_(k even >= 2) (+-1)^(k/2) a^k / (k k!); Ei = gamma + log a +
                // sum_(k >= 1) a^k / (k k!). At infinity Ei(a) = e^a sum_k k! / a^(k+1) (the exponential becomes
                // the prefactor), Shi, Chi = (Ei(a) -+ Ei(-a))/2 (Chi for a leading coefficient > 0), li(a) =
                // li at 1 through Ei(log a) (log terms). Elsewhere the Taylor series of the
                // generic rule below. The limits of Si, Ci at infinity: limits.cpp.
                Builtin b = h->builtin;
                NodeP a = build(cn.args[0]);
                Context* c = ctx;
                if (b == Builtin::LogIntegral) {
                    if (infinite(a))
                        throw UnsupportedDomainError("series: logIntegral at infinity is an expansion in 1/log x (use limit)");
                    if (a->pre != ctx->one()) break;
                    Expr a0 = r.to_expr(regular_constant(a, "logIntegral"));
                    if (is_zero(a0))
                        throw UnsupportedDomainError("series: logIntegral at 0 is an expansion in 1/log x (use limit)");
                    if (is_one(a0))
                        return build(call(B(Builtin::ExpIntegralEi), {call(B(Builtin::Log), {cn.args[0]}, ctx)}, ctx));
                    break;
                }
                if (infinite(a) || (b == Builtin::ExpIntegralEi && log_singular_constant(a))) {
                    if (b == Builtin::ExpIntegralEi) {
                        NodeP w = inverse(a);
                        NodeP asy = compose(w, [c](long k) -> Expr { return k <= 0 ? c->zero() : number(c, factorial(k - 1)); });
                        return times(exp_of(a), asy);
                    }
                    if (b == Builtin::SinhIntegral || b == Builtin::CoshIntegral) {
                        long va = a->valuation();
                        Expr lead = r.to_expr(a->at(va));
                        bool pos = is_number(lead) && num_of(lead).is_real() && num_of(lead).is_positive_real();
                        bool neg_ = is_number(lead) && num_of(lead).is_real() && num_of(lead).is_negative_real();
                        if (b == Builtin::CoshIntegral && !pos)
                            throw UnsupportedDomainError("series: coshIntegral at -infinity is complex (not supported)");
                        if (!pos && !neg_)
                            throw UnsupportedDomainError("series: sinhIntegral at infinity with a leading term of unknown sign");
                        if (neg_)       // Shi is odd
                            return build(neg(call(B(Builtin::SinhIntegral), {neg(cn.args[0])}, ctx)));
                        // a -> +oo: the e^(-a) part is beyond all orders
                        return scaled(build(call(B(Builtin::ExpIntegralEi), {cn.args[0]}, ctx)), r.from_num(Num(1, 2)));
                    }
                    throw UnsupportedDomainError("series: '" + h->name + "' at infinity oscillates (see limit)");
                }
                if (a->pre != ctx->one()) break;
                Expr a0 = r.to_expr(regular_constant(a, "an exponential integral"));
                if (!is_zero(a0)) break;
                bool odd_kind = b == Builtin::SinIntegral || b == Builtin::SinhIntegral;
                bool alt = b == Builtin::SinIntegral || b == Builtin::CosIntegral;
                NodeP ser = compose(a, [c, odd_kind, alt, b](long k) -> Expr {
                    if (k <= 0) return c->zero();
                    if (b == Builtin::ExpIntegralEi) return number(c, Num(1) / (Num(k) * factorial(k)));
                    if ((k % 2 == 1) != odd_kind) return c->zero();
                    Num v = Num(1) / (Num(k) * factorial(k));
                    if (alt && ((odd_kind ? (k - 1) / 2 : k / 2) % 2 == 1)) v = -v;
                    return number(c, v);
                });
                if (odd_kind) return ser;
                Expr gam = wolfsymb::constant(ctx, ConstantId::EulerGamma);
                return make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{log_of(a), r.one()}, {ser, r.one()}},
                                        r.from_expr(gam));
            }
            case Builtin::GammaUpper: case Builtin::GammaRegularized: {
                // z -> infinity with a free of the variable: Gamma(a, z) ~ z^(a-1) exp(-z) sum_k (a-1)(a-2)...(a-k) z^(-k)
                // (DLMF 8.11.2; |arg z| < 3 pi/2); Q(a, z) the same divided by Gamma(a). At finite z the generic rule.
                if (depends(cn.args[0])) break;
                NodeP z = build(cn.args[1]);
                if (!infinite(z)) break;
                Context* c = ctx;
                Expr pa = cn.args[0];
                NodeP asy = compose(inverse(z), [c, pa](long k) -> Expr {
                    Expr f = c->one();
                    for (long j = 1; j <= k; ++j) f = mul(f, sub(pa, number(c, Num(j))));
                    return f;
                });
                Expr pref = mul(pow(cn.args[1], sub(pa, c->one())), call(B(Builtin::Exp), {neg(cn.args[1])}, ctx));
                if (h->builtin == Builtin::GammaRegularized) pref = div(pref, call(B(Builtin::Gamma), {pa}, ctx));
                return times(build(pref), asy);
            }
            case Builtin::Gamma: return gamma_of(build(cn.args[0]));
            case Builtin::EllipticK: case Builtin::EllipticE: {
                // At m = 0 (where the derivative formulas divide by m): K = pi/2 sum c_k m^k,
                // E = pi/2 sum c_k m^k / (1 - 2k), c_k = (binom(2k, k) / 4^k)^2.
                NodeP a = build(cn.args[0]);
                if (a->pre != ctx->one() || !is_zero(r.to_expr(regular_constant(a, "an elliptic integral")))) break;
                Context* c = ctx;
                bool second = h->builtin == Builtin::EllipticE;
                return compose(a, [c, second](long k) -> Expr {
                    fmpz_t bin;
                    fmpz_init(bin);
                    fmpz_bin_uiui(bin, (ulong)(2 * k), (ulong)k);
                    Num ck = Num(bin) / Num(4).pow_si(k);
                    fmpz_clear(bin);
                    ck = ck * ck;
                    if (second) ck = ck / Num(1 - 2 * k);
                    return mul(number(c, ck * Num(1, 2)), wolfsymb::constant(c, ConstantId::Pi));
                });
            }
            case Builtin::PolyGamma: {
                if (depends(cn.args[0])) throw UnsupportedDomainError("series: polygamma order must not depend on the variable");
                if (!is_integer_number(cn.args[0]) || num_of(cn.args[0]).is_negative_real())
                    throw UnsupportedDomainError("series: polygamma order must be a non-negative integer");
                long m = num_of(cn.args[0]).get_si();
                NodeP a = build(cn.args[1]);
                if (infinite(a)) {
                    // psi(a) = log a - 1/(2a) - sum B_2k/(2k) a^-2k;
                    // psi^(m)(a) = (-1)^(m+1) [(m-1)!/a^m + m!/(2 a^(m+1)) + sum B_2k (2k+m-1)!/(2k)! a^-(2k+m)].
                    Context* c = ctx;
                    NodeP w = inverse(a);
                    NodeP ser = compose(w, [c, m](long k) -> Expr {
                        if (k <= 0) return c->zero();
                        Num v(0);
                        if (m == 0) {
                            if (k == 1) v = Num(-1, 2);
                            else if (k % 2 == 0) {
                                fmpq_t b;
                                fmpq_init(b);
                                arith_bernoulli_number(b, (ulong)k);
                                v = -(Num(b, Num(0).im()) / Num(k));
                                fmpq_clear(b);
                            }
                        } else {
                            Num sign = (m % 2 == 1) ? Num(1) : Num(-1);  // (-1)^(m+1)
                            if (k == m) v = factorial(m - 1);
                            else if (k == m + 1) v = factorial(m) / Num(2);
                            else if (k > m + 1 && (k - m) % 2 == 0) {
                                long two_k = k - m;
                                fmpq_t b;
                                fmpq_init(b);
                                arith_bernoulli_number(b, (ulong)two_k);
                                v = Num(b, Num(0).im()) * factorial(two_k + m - 1) / factorial(two_k);
                                fmpq_clear(b);
                            }
                            v = sign * v;
                        }
                        return number(c, v);
                    });
                    if (m == 0) return make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{log_of(a), r.one()}, {ser, r.one()}}, r.zero());
                    return ser;
                }
                Expr a0 = r.to_expr(regular_constant(a, "polygamma"));
                if (is_integer_number(a0) && !num_of(a0).is_positive_real())
                    throw UnsupportedDomainError("series: polygamma at a pole is not supported yet");
                Context* c = ctx;
                return compose(a, [c, m, a0](long k) {
                    return mul(polygamma_value(c, m + k, a0), number(c, Num(1) / factorial(k)));
                });
            }
            case Builtin::Zeta: {
                NodeP a = build(cn.args[0]);
                Expr a0 = r.to_expr(regular_constant(a, "zeta"));
                if (is_one(a0)) {
                    // zeta(s) = 1/(s - 1) + sum_n (-1)^n gamma_n (s - 1)^n / n!  (Stieltjes constants)
                    NodeP h = add_const(a, r.from_num(Num(-1)));
                    Context* c = ctx;
                    NodeP reg = compose(h, [c](long k) -> Expr {
                        Expr g = call(c->builtin(Builtin::StieltjesGamma), {integer(c, k)}, c);
                        return mul(g, number(c, (k % 2 ? Num(-1) : Num(1)) / factorial(k)));
                    });
                    return make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{inverse(h), r.one()}, {reg, r.one()}}, r.zero());
                }
                Context* c = ctx;
                const Head* zh = h;
                return compose(a, [c, zh, a0](long k) -> Expr {
                    Expr v = k == 0 ? call(zh, {a0}, c) : call(c->derivative(zh, {(int)k}), {a0}, c);
                    return mul(v, number(c, Num(1) / factorial(k)));
                });
            }
            default:
                break;
        }
    }
    if (h->special == Special::Eta && !h->is_derivative()) {
        // eta(a, s1, ..., sk) (ETA-1): asymptotic series at a -> oo, the shift
        // relation at the poles a -> -i n, Taylor coefficients elsewhere.
        EtaWord w = eta_indices(e, 1);
        for (size_t i = 1; i < cn.args.size(); ++i)
            if (depends(cn.args[i])) throw UnsupportedDomainError("series: eta indices must be constants");
        // A divergent word: polynomial in eta_1(a) = I polygamma(0, -I a) with convergent words
        // (used at infinity and at regular points; at a pole the shift relation comes first).
        auto divergent = [&]() {
            auto parts = eta_regularize(w);
            Expr e1 = mul(imaginary_unit(ctx), call(ctx->builtin(Builtin::PolyGamma),
                                                    {ctx->zero(), mul(neg(imaginary_unit(ctx)), cn.args[0])}, ctx));
            std::vector<Expr> terms;
            for (size_t k = 0; k < parts.size(); ++k)
                for (auto& [y, v] : parts[k])
                    terms.push_back(mul(ctx, {number(ctx, v), pow_si(e1, (long)k), eta_call(cn.args[0], y)}));
            return build(add(ctx, terms));
        };
        NodeP a = build(cn.args[0]);
        Context* c = ctx;
        if (infinite(a)) {
            if (w[0] == 1) return divergent();
            NodeP inv = inverse(a);
            eta_asymptotic(w, 1);
            return compose(inv, [c, w](long k) { return number(c, eta_asymptotic(w, k + 1)[k]); });
        }
        Expr a0 = r.to_expr(regular_constant(a, "eta"));
        if (is_number(a0) && fmpq_is_zero(num_of(a0).re()) && fmpz_is_one(fmpq_denref(num_of(a0).im())) &&
            fmpz_sgn(fmpq_numref(num_of(a0).im())) <= 0) {
            // eta_w(a) = Z_w eta_w(a + i) + Z_w' a^(-|s_k|) eta_{w'}(a + i), also for divergent words
            Expr ai = add(cn.args[0], imaginary_unit(ctx));
            EtaWord wp(w.begin(), w.end() - 1);
            return build(add(mul(integer(ctx, eta_twist(w)), eta_call(ai, w)),
                             mul(integer(ctx, eta_twist(wp)), mul(pow_si(cn.args[0], -eta_index(w.back())), eta_call(ai, wp)))));
        }
        // Lattice points i m (m >= 1): Taylor coefficients from regularised values, no products.
        bool lattice = is_number(a0) && fmpq_is_zero(num_of(a0).re()) && fmpz_is_one(fmpq_denref(num_of(a0).im()));
        if (w[0] == 1 && !lattice) return divergent();
        return compose(a, [c, w, a0](long k) { return eta_taylor_coeff(c, w, a0, k); });
    }
    if (h->special == Special::ZSum && !h->is_derivative()) return build(zsum_to_ssum(e));
    if ((h->special == Special::SSum || h->special == Special::SSumEven || h->special == Special::SSumOdd) &&
        !h->is_derivative()) {
        // Nested harmonic sums (polylog/ssum.hpp): Laurent series at the integers, the asymptotic series at +oo.
        std::vector<int> w;
        if (!polylog_indices(cn.args, 1, w)) throw UnsupportedDomainError("series: the indices of nested sums must be integers");
        int parity = h->special == Special::SSumEven ? 1 : h->special == Special::SSumOdd ? -1 : 0;
        NodeP a = build(cn.args[0]);
        Context* c = ctx;
        if (infinite(a)) {
            Expr lead = r.to_expr(a->at(a->valuation()));
            if (is_number(lead) ? num_of(lead).is_real() && num_of(lead).is_negative_real() : obviously_positive(neg(lead)))
                throw UnsupportedDomainError("series: nested sums have poles towards -oo");
            NodeP inv = inverse(a), lg = add_const(log_of(a), r.from_expr(wolfsymb::constant(c, ConstantId::EulerGamma)));
            NodeP res = nullptr;
            for (int p = ssum_asymptotic_logs(w); p >= 0; --p) {
                NodeP cp = compose(inv, [c, w, parity, p](long k) { return ssum_asymptotic_coeff(c, w, parity, k, p); });
                res = res ? make<SumNode<R>>(std::vector<std::pair<NodeP, T>>{{times(res, lg), r.one()}, {cp, r.one()}}, r.zero())
                          : cp;
            }
            return res;
        }
        Expr a0 = r.to_expr(regular_constant(a, "a nested sum"));
        if (is_integer_number(a0) && num_of(a0).fits_si()) {
            long n0 = num_of(a0).get_si();
            long low = ssum_leading(c, w, n0, parity);
            NodeP d = add_const(a, r.from_num(Num(-n0)));
            NodeP reg = compose(d, [c, w, n0, parity, low](long k) { return ssum_laurent_coeff(c, w, n0, parity, k + low); });
            return low ? times(power(d, integer(c, low)), reg) : reg;
        }
        // elsewhere: Taylor coefficients from the derivatives
        Expr v = fresh_symbol(ctx, e, "s");
        auto ders = std::make_shared<std::vector<Expr>>();
        {
            std::vector<Expr> args(cn.args.begin(), cn.args.end());
            args[0] = v;
            ders->push_back(call(h, args, c));
        }
        return compose(a, [c, ders, v, a0](long k) {
            while ((long)ders->size() <= k) ders->push_back(diff(ders->back(), v));
            return mul(number(c, Num(1) / factorial(k)), substitute((*ders)[(size_t)k], ExprMap<Expr>{{v, a0}}));
        });
    }
    if (h->special == Special::HPL && !h->is_derivative()) {
        // Harmonic polylogarithm H(w; a) (a-notation letters -1, 0, 1).
        std::vector<int> w;
        if (!polylog_indices(cn.args, 1, w)) throw UnsupportedDomainError("series: hpl letters must be -1, 0, 1");
        for (size_t i = 1; i < cn.args.size(); ++i)
            if (depends(cn.args[i])) throw UnsupportedDomainError("series: hpl letters must be constants");
        if (w.empty()) return constant(r.one());
        const Expr& arg = cn.args[0];
        if (w.back() == 0) {
            // Trailing zeros: H(u, 0^r) = H(0^r) H(u) - (the other shuffles of 0^r into u), recursively,
            // so only log(a) = H(0; a) and words without trailing zeros remain.
            size_t r0 = 0;
            while (r0 < w.size() && w[w.size() - 1 - r0] == 0) ++r0;
            std::vector<int> u(w.begin(), w.end() - (long)r0);
            Expr logs = mul(number(ctx, Num(1) / factorial((long)r0)),
                            pow_si(call(ctx->builtin(Builtin::Log), {arg}, ctx), (long)r0));
            if (u.empty()) return build(logs);
            auto hpl_of = [&](const std::vector<int>& v) {
                std::vector<Expr> a{arg};
                for (int x : v) a.push_back(integer(ctx, x));
                return call(h, a, ctx);
            };
            std::vector<Expr> parts{mul(logs, hpl_of(u))};
            // All interleavings of r0 zeros into u, except u followed by 0^r0.
            size_t n = u.size() + r0;
            std::vector<char> pick(n, 0);
            std::fill(pick.begin(), pick.begin() + (long)r0, 1);
            std::sort(pick.begin(), pick.end());
            do {
                std::vector<int> v(n);
                size_t i = 0;
                for (size_t k = 0; k < n; ++k) v[k] = pick[k] ? 0 : u[i++];
                if (v == w) continue;
                parts.push_back(neg(hpl_of(v)));
            } while (std::next_permutation(pick.begin(), pick.end()));
            return build(add(ctx, parts));
        }
        NodeP a = build(arg);
        if (infinite(a)) throw UnsupportedDomainError("series: hpl at an infinite argument is not supported yet");
        Expr a0 = r.to_expr(regular_constant(a, "hpl"));
        Context* c = ctx;
        if (is_zero(a0)) {
            // H(w; t) = sum_n c_n t^n from H(m, v; t) = int_0^t f_m H(v), f_0 = 1/s, f_(+-1) = 1/(1 -+ s).
            auto coeffs = std::make_shared<std::vector<std::vector<Num>>>();
            auto wc = w;
            auto extend = [coeffs, wc](long N) {
                auto& cs = *coeffs;  // cs[d]: series of the suffix of length d, indices 0..N
                if (!cs.empty() && (long)cs[0].size() > N) return;
                cs.assign(wc.size() + 1, std::vector<Num>(N + 1, Num(0)));
                cs[0][0] = Num(1);  // the empty word
                for (size_t d = 1; d <= wc.size(); ++d) {
                    int m = wc[wc.size() - d];
                    const auto& prev = cs[d - 1];
                    auto& cur = cs[d];
                    Num acc(0);
                    for (long n = 1; n <= N; ++n) {
                        // integrand coefficient of s^(n-1)
                        if (m == 0) acc = prev[n];  // (1/s) * sum prev_n s^n
                        else if (m == 1) acc = acc + prev[n - 1];
                        else acc = prev[n - 1] - acc;  // sum_j (-1)^(n-1-j) prev_j
                        cur[n] = acc / Num(n);
                    }
                }
            };
            return compose(a, [c, coeffs, extend, wc](long k) -> Expr {
                extend(std::max(k, 8L) * 2);
                return number(c, (*coeffs)[wc.size()][k]);
            });
        }
        if (is_number(a0) && num_of(a0) == Num(-1)) {
            // H(w; -x) = (-1)^(#nonzero letters) H(-w; x): reduce to the expansion at +1.
            int sign = 1;
            std::vector<Expr> args{neg(arg)};
            for (int x : w) {
                if (x) sign = -sign;
                args.push_back(integer(ctx, -x));
            }
            return build(mul(integer(ctx, sign), call(h, args, ctx)));
        }
        if (is_number(a0) && num_of(a0) == Num(1)) {
            // The expansion is real where the argument approaches 1 from below: 1 - a ~ d t^v must be
            // positive on the side of approach (t > 0 for side +1, t < 0 for side -1).
            NodeP gap = build(sub(ctx->one(), arg));
            long v = gap->valuation();
            Expr d = r.to_expr(gap->at(v));
            if (is_number(d) && num_of(d).is_real()) {
                bool odd = (v / den) % 2 != 0 && v % den == 0;
                bool positive = num_of(d).is_positive_real() != (left() && odd);
                if (!positive || (left() && v % den != 0))
                    throw UnsupportedDomainError("series: here the hpl argument approaches 1 from above; expand from the other side "
                                                 "(side=-1 for x < point, side=+1 for x > point), where the HPLs are real");
            }
        }
        if (is_number(a0) && num_of(a0) == Num(1)) {
            // x = 1 - t (letters 0 and 1; a letter -1 would need the letter 2):
            //   H(m w'; 1 - t) = H_reg(m w'; 1) - sum_v c_v H(mbar v; t),  mbar swaps 0 <-> 1,
            // with H(w'; 1 - t) = sum_v c_v H(v; t) and H_reg(.; 1) the shuffle-regularised value (H(1; 1) = 0).
            for (int x : w)
                if (x == -1) throw UnsupportedDomainError("series: hpl with letters 1 and -1 at x = 1 needs the letter 2 (not supported)");
            using Word = std::vector<int>;
            auto hpl_at = [&](const Expr& at, const Word& v) {
                std::vector<Expr> a{at};
                for (int x : v) a.push_back(integer(ctx, x));
                return call(h, a, ctx);
            };
            std::map<Word, Expr> reg_memo;
            std::function<Expr(const Word&)> hreg = [&](const Word& v) -> Expr {
                if (v.empty()) return ctx->one();
                if (v[0] != 1) return hpl_at(ctx->one(), v);
                auto it = reg_memo.find(v);
                if (it != reg_memo.end()) return it->second;
                size_t k = 0;
                while (k < v.size() && v[k] == 1) ++k;
                // H(1) H(rest) = k H(v) + (words with fewer leading 1s); H_reg(1) = 0.
                Word rest(v.begin() + 1, v.end());
                std::map<Word, long> sh;
                size_t n = rest.size() + 1;
                for (size_t pos = 0; pos < n; ++pos) {
                    Word x(rest.begin(), rest.begin() + (long)pos);
                    x.push_back(1);
                    x.insert(x.end(), rest.begin() + (long)pos, rest.end());
                    sh[x] += 1;
                }
                std::vector<Expr> parts;
                for (auto& [x, m] : sh)
                    if (x != v) parts.push_back(mul(integer(ctx, -m), hreg(x)));
                Expr r = mul(number(ctx, Num(1) / Num((long)k)), add(ctx, parts));
                reg_memo.emplace(v, r);
                return r;
            };
            std::map<Word, std::map<Word, Expr>> tmemo;
            std::function<std::map<Word, Expr>(const Word&)> T = [&](const Word& v) -> std::map<Word, Expr> {
                if (v.empty()) return {{Word{}, ctx->one()}};
                auto it = tmemo.find(v);
                if (it != tmemo.end()) return it->second;
                std::map<Word, Expr> out{{Word{}, hreg(v)}};
                int mbar = v[0] == 0 ? 1 : 0;
                for (auto& [x, c] : T(Word(v.begin() + 1, v.end()))) {
                    Word y{mbar};
                    y.insert(y.end(), x.begin(), x.end());
                    auto jt = out.find(y);
                    Expr t = neg(c);
                    if (jt == out.end()) out.emplace(y, t);
                    else jt->second = add(jt->second, t);
                }
                tmemo.emplace(v, out);
                return out;
            };
            Expr t = sub(ctx->one(), arg);
            std::vector<Expr> parts;
            for (auto& [x, c] : T(w)) parts.push_back(mul(c, x.empty() ? ctx->one() : hpl_at(t, x)));
            return build(add(ctx, parts));
        }
        // Taylor coefficients: H^(k)(m v; x) = sum_j C(k-1, j) f_m^(k-1-j)(x) H^(j)(v; x).
        auto memo = std::make_shared<std::map<std::pair<size_t, long>, Expr>>();
        const Head* hh = h;
        auto Dp = std::make_shared<std::function<Expr(size_t, long)>>();
        *Dp = [c, hh, w, a0, memo, Dp](size_t d, long k) -> Expr {  // d = suffix length
            auto key = std::make_pair(d, k);
            auto it = memo->find(key);
            if (it != memo->end()) return it->second;
            Expr out;
            if (d == 0) {
                out = k == 0 ? c->one() : c->zero();
            } else if (k == 0) {
                std::vector<Expr> args{a0};
                for (size_t i = w.size() - d; i < w.size(); ++i) args.push_back(integer(c, w[i]));
                out = call(hh, args, c);
            } else {
                int m = w[w.size() - d];
                std::vector<Expr> parts;
                for (long j = 0; j <= k - 1; ++j) {
                    long n = k - 1 - j;  // f_m^(n)(a0)
                    Expr fn;
                    Num nf = factorial(n);
                    if (m == 0) fn = mul(number(c, n % 2 ? -nf : nf), pow_si(a0, -(n + 1)));
                    else if (m == 1) fn = mul(number(c, nf), pow_si(sub(c->one(), a0), -(n + 1)));
                    else fn = mul(number(c, n % 2 ? -nf : nf), pow_si(add(c->one(), a0), -(n + 1)));
                    Num bin = factorial(k - 1) / (factorial(j) * factorial(k - 1 - j));
                    parts.push_back(mul(c, {number(c, bin), fn, (*Dp)(d - 1, j)}));
                }
                out = add(c, parts);
            }
            memo->emplace(key, out);
            return out;
        };
        return compose(a, [c, Dp, w](long k) { return mul((*Dp)(w.size(), k), number(c, Num(1) / factorial(k))); });
    }
    if (hypergeom::is_hyper_head(h)) {
        // Hypergeometric heads (HG-02), parameters constant: the series coefficients at z = 0, Taylor
        // coefficients from d/dz at other regular points; branch points and cuts are refused (germs: HG3).
        auto hc = std::make_shared<hypergeom::HyperCall>(*hypergeom::describe(e));
        bool params = false;
        for (const Expr& p : hc->upper) params = params || depends(p);
        for (const Expr& p : hc->lower) params = params || depends(p);
        if (!params) {
            NodeP a = build(hc->z);
            if (infinite(a))
                throw UnsupportedDomainError("series: '" + h->name + "' at infinity is an asymptotic expansion (HG3)");
            Expr a0 = r.to_expr(regular_constant(a, "a hypergeometric function"));
            Context* c = ctx;
            int cut = hypergeom::cut_kind(*hc);
            if (is_zero(a0)) {
                if (hc->tricomi)
                    throw UnsupportedDomainError("series: hypergeometricU has a branch point at z = 0");
                if (cut == 3)
                    throw UnsupportedDomainError("series: '" + h->name + "' with p > q + 1 is a divergent series");
                return compose(a, [c, hc](long k) { return hypergeom::taylor_coefficient(c, *hc, k); });
            }
            bool real = is_number(a0) && num_of(a0).is_real();
            if (cut == 3 || (cut == 1 && real && fmpq_cmp_si(num_of(a0).re(), 1) >= 0) ||
                (cut == 2 && real && fmpq_sgn(num_of(a0).re()) <= 0))
                throw UnsupportedDomainError("series: the expansion point is a branch point or lies on the cut of '" +
                                             h->name + "' (a local germ: HG3)");
            Expr s = fresh_symbol(ctx, e, "s");
            std::vector<Expr> args_s = cn.args;
            args_s.back() = s;
            auto ders = std::make_shared<std::vector<Expr>>(1, call(h, args_s, ctx));
            return compose(a, [c, s, a0, ders](long k) -> Expr {
                while ((long)ders->size() <= k) ders->push_back(diff(ders->back(), s));
                ExprMap<Expr> at;
                at.emplace(s, a0);
                return mul(substitute((*ders)[k], at), number(c, Num(1) / factorial(k)));
            });
        }
        if (h->arity < 0)
            throw UnsupportedDomainError("series: '" + h->name + "' in its parameters is not available yet (HG4)");
    }
    if (h->arity < 0) throw UnsupportedDomainError("series: unsupported function '" + h->name + "'");
    if (!h->is_derivative()) {
        switch (h->builtin) {  // not analytic in the expansion variable: no Taylor series through derivative heads
            case Builtin::Re: case Builtin::Im: case Builtin::Conjugate: case Builtin::Abs: case Builtin::Arg:
            case Builtin::ATan2: case Builtin::Lt: case Builtin::Le: case Builtin::Eq: case Builtin::Ne:
            case Builtin::Not: case Builtin::Floor: case Builtin::Ceil: case Builtin::Truncate: case Builtin::Round:
            case Builtin::FractionalPart: case Builtin::Sign: case Builtin::UnitStep:
                throw UnsupportedDomainError("series: '" + h->name + "' is not analytic in the expansion variable");
            default: break;
        }
    }
    // User functions and derivative heads: Taylor expansion in the one
    // argument that depends on the variable.
    int dep_arg = -1;
    for (size_t i = 0; i < cn.args.size(); ++i)
        if (depends(cn.args[i])) {
            if (dep_arg >= 0) throw UnsupportedDomainError("series: functions of several expanding arguments are not supported");
            dep_arg = (int)i;
        }
    NodeP a = build(cn.args[dep_arg]);
    Expr a0 = r.to_expr(regular_constant(a, "a function"));
    std::vector<Expr> args0 = cn.args;
    args0[dep_arg] = a0;
    Context* c = ctx;
    if (!h->is_derivative()) {  // Taylor expansion at a singular point of the head would be wrong, not just undecided
        bool zero = a0.kind() == Kind::Number && num_of(a0).is_zero();
        switch (h->builtin) {
            case Builtin::BesselK: case Builtin::BesselY: case Builtin::ExpIntegralEi: case Builtin::CosIntegral:
            case Builtin::CoshIntegral:
                if (zero) throw UnsupportedDomainError("series: '" + h->name + "' is singular at the expansion point");
                break;
            case Builtin::BesselJ: case Builtin::BesselI:
                if (zero && !(cn.args[0].kind() == Kind::Number && num_of(cn.args[0]).is_integer()))
                    throw UnsupportedDomainError("series: '" + h->name + "' of a non-integer order is singular at 0");
                break;
            case Builtin::GammaUpper: case Builtin::GammaRegularized:  // z^a at z = 0 (a Taylor expansion would be wrong)
                // entire in z for a positive integer a (Gamma(n, z) = (n-1)! exp(-z) sum_(k<n) z^k/k!)
                if (dep_arg == 1 && zero &&
                    !(cn.args[0].kind() == Kind::Number && num_of(cn.args[0]).is_integer() && num_of(cn.args[0]).is_positive_real()))
                    throw UnsupportedDomainError("series: '" + h->name + "' is singular at z = 0");
                break;
            case Builtin::ExpIntegralE:
                if (zero) throw UnsupportedDomainError("series: 'expIntegralE' is singular at the expansion point");
                break;
            default: break;
        }
    }
    if (!h->is_derivative() && h->builtin != Builtin::None) {
        // A built-in without a rule of its own (erf, Bessel, Airy, elliptic, exponential integrals):
        // f^(k)(a0)/k! from its closed-form derivatives in a fresh variable (derivative heads only where
        // it has none, e.g. in a Bessel order).
        Expr s = fresh_symbol(ctx, e, "s");
        std::vector<Expr> args_s = cn.args;
        args_s[dep_arg] = s;
        auto ders = std::make_shared<std::vector<Expr>>(1, call(h, args_s, ctx));
        return compose(a, [c, s, a0, ders](long k) -> Expr {
            while ((long)ders->size() <= k) ders->push_back(diff(ders->back(), s));
            ExprMap<Expr> at;
            at.emplace(s, a0);
            return mul(substitute((*ders)[k], at), number(c, Num(1) / factorial(k)));
        });
    }
    return compose(a, [c, h, args0, dep_arg](long k) -> Expr {
        std::vector<int> orders(h->arity, 0);
        orders[dep_arg] = (int)k;
        const Head* dh = k == 0 ? h : c->derivative(h, orders);
        return mul(call(dh, args0, c), number(c, Num(1) / factorial(k)));
    });
}


template Engine<NumRing>::NodeP Engine<NumRing>::build_call(const Expr&);
template Engine<ExprRing>::NodeP Engine<ExprRing>::build_call(const Expr&);
template Engine<RFRing>::NodeP Engine<RFRing>::build_call(const Expr&);

}  // namespace wolfsymb::series_detail
