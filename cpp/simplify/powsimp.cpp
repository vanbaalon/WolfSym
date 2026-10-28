#include "simplify/powsimp.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

#include <flint/fmpz_factor.h>

#include "expr/ops.hpp"
#include "numeric/eval.hpp"
#include "simplify/kernel_api.hpp"
#include "simplify/profile.hpp"
#include "tools/tools.hpp"

namespace wolfsymb::simp {

namespace {

const std::string& log_name() {
    static const std::string s = "log";
    return s;
}

// powsimp._num: an integer as a number, a fraction as number(p)/number(q)
Expr py_num(Context* c, const Num& q) {
    if (q.is_integer()) return number(c, q);
    return div(number(c, Num(fmpq_numref(q.re()))), number(c, Num(fmpq_denref(q.re()))));
}

Expr log_of(const Expr& x) {
    Context* c = x.ctx();
    return call(c->builtin(Builtin::Log), {x}, c);
}

// _split_power: (base, exponent) of a power, (f, null) otherwise
std::pair<Expr, Expr> split_pow(const Expr& f) {
    if (f.kind() == Kind::Pow) {
        const auto& a = args(f);
        return {a[0], a[1]};
    }
    return {f, Expr()};
}

// prime factorisation of a positive integer, primes ascending (powsimp._primes)
std::vector<std::pair<Num, long>> primes(const fmpz_t n) {
    std::vector<std::pair<Num, long>> out;
    if (fmpz_cmp_ui(n, 1) <= 0) return out;
    fmpz_factor_t f;
    fmpz_factor_init(f);
    fmpz_factor(f, n);
    for (slong i = 0; i < f->num; ++i) out.emplace_back(Num(f->p + i), (long)f->exp[i]);
    fmpz_factor_clear(f);
    std::sort(out.begin(), out.end(), [](const auto& a, const auto& b) { return a.first.compare(b.first) < 0; });
    return out;
}

class Positive {
public:
    explicit Positive(Oracle& o) : oracle_(o) {}
    bool operator()(const Expr& a) {
        auto it = memo_.find(a);
        if (it != memo_.end()) return it->second;
        bool r = test(a);
        memo_.emplace(a, r);
        return r;
    }

private:
    bool test(const Expr& a) {
        if (a.kind() == Kind::Number) {
            auto q = real_number(a);
            return q && q->is_positive_real();
        }
        try {
            if (free_symbols(a).empty()) {
                BallResult b = evaluate_arb(a, 30);
                return b.certified && b.imag_d == 0 && b.real_d > 4 * b.radius && b.real_d > 0;
            }
            Context* c = a.ctx();
            return oracle_.ask(call(c->builtin(Builtin::Lt), {c->zero(), a}, c)) == Tri::True;
        } catch (const std::exception& ex) {
            rethrow_if_fatal(ex);
            return false;
        }
    }
    Oracle& oracle_;
    ExprMap<bool> memo_;
};

bool is_real_for_sqrt(const Expr& f, Oracle& oracle) {
    if (f.kind() == Kind::Number) return real_number(f).has_value();
    try {
        Context* c = f.ctx();
        return oracle.ask(call(c->function("element", 2), {f, symbol(c, "reals")}, c)) == Tri::True;
    } catch (const std::exception& ex) {
        rethrow_if_fatal(ex);
        return false;
    }
}

// _distribute: c*(a + b) with a rational c as the expanded sum (the kernel would split c^n off (c (a+b))^n)
Expr distribute(const Expr& base) {
    if (base.kind() == Kind::Mul) {
        int nums = 0;
        std::vector<Expr> rest;
        for (const Expr& a : args(base)) {
            if (a.kind() == Kind::Number) ++nums;
            else rest.push_back(a);
        }
        if (nums == 1 && rest.size() == 1 && rest[0].kind() == Kind::Add) return api_expand(base);
    }
    return base;
}

// _expanded: the expansion of a product with a sum factor, or the base itself
Expr expanded(const Expr& base) {
    if (base.kind() == Kind::Mul) {
        bool sum = false;
        for (const Expr& a : args(base)) sum |= a.kind() == Kind::Add;
        if (sum) {
            try {
                return api_expand(base);
            } catch (const std::exception& ex) {
                rethrow_if_fatal(ex);
                return base;
            }
        }
    }
    return base;
}

Expr spread_base(const Expr& node) {
    const Expr b = args(node)[0];
    if (b.kind() != Kind::Mul) return node;
    Expr nb = distribute(b);
    if (nb == b) return node;
    Expr out = pow(nb, args(node)[1]);
    return out.kind() == Kind::Pow && leaf_count(out) <= leaf_count(node) ? out : node;
}

Expr sqrt_abs(const Expr& node, Oracle& oracle) {
    if (node.kind() != Kind::Pow) return node;
    auto ev = real_number(args(node)[1]);
    if (!ev || !is_half(*ev)) return node;
    const Expr base = args(node)[0];
    std::vector<Expr> parts = base.kind() == Kind::Mul ? args(base) : std::vector<Expr>{base};
    std::vector<Expr> out, rest;
    Context* c = node.ctx();
    for (const Expr& f : parts) {
        auto [b, m] = split_pow(f);
        std::optional<Num> mv;
        if (m) mv = real_number(m);
        if (mv && mv->is_integer() && mv->is_positive_real() && fmpz_is_even(fmpq_numref(mv->re())) &&
            b.kind() != Kind::Number && is_real_for_sqrt(b, oracle)) {
            fmpz_t h;
            fmpz_init(h);
            fmpz_fdiv_q_ui(h, fmpq_numref(mv->re()), 2);
            Num half_m(h);
            fmpz_clear(h);
            Context* bc = b.ctx();
            out.push_back(pow(call(bc->builtin(Builtin::Abs), {b}, bc), number(c, half_m)));
        } else {
            rest.push_back(f);
        }
    }
    if (out.empty()) return node;
    Expr nw = mul(mul(out[0].ctx(), out), rest.empty() ? Context::default_context()->one()
                                                        : pow(mul(rest[0].ctx(), rest), rest[0].ctx()->half()));
    return leaf_count(nw) < leaf_count(node) ? nw : node;
}

Expr absorb(Expr node, Positive& positive) {
    for (int round = 0; round < 3; ++round) {
        if (node.kind() != Kind::Mul) return node;
        std::vector<Expr> as_ = args(node);
        bool done = false;
        for (size_t i = 0; i < as_.size() && !done; ++i) {
            const Expr fi = as_[i];
            auto [b, k] = split_pow(fi);
            std::optional<Num> kv;
            if (!k) kv = Num(1);
            else kv = real_number(k);
            if (fi.kind() == Kind::Number || !kv || !kv->is_integer() || kv->is_zero() || !positive(b) ||
                b.kind() == Kind::Number)
                continue;
            for (size_t j = 0; j < as_.size(); ++j) {
                const Expr fj = as_[j];
                if (j == i || fj.kind() != Kind::Pow) continue;
                auto evq = real_number(args(fj)[1]);
                if (!evq || fmpz_cmp_ui(fmpq_denref(evq->re()), 2) != 0) continue;
                Num m = *kv / *evq;
                if (!m.is_integer()) continue;
                Expr nb;
                try {
                    nb = api_together(api_together(mul(pow(b, number(b.ctx(), m)), args(fj)[0])));
                } catch (const std::exception& ex) {
                    rethrow_if_fatal(ex);
                    continue;
                }
                Expr nw = pow(nb, args(fj)[1]);
                if (leaf_count(nw) < leaf_count(mul(fi.ctx(), {fi, fj}))) {
                    std::vector<Expr> keep;
                    for (size_t t = 0; t < as_.size(); ++t)
                        if (t != i && t != j) keep.push_back(as_[t]);
                    keep.push_back(nw);
                    node = mul(keep[0].ctx(), keep);
                    done = true;
                    break;
                }
            }
        }
        if (!done) return node;
    }
    return node;
}

Expr merge_product(const Expr& node, Positive& positive, bool strict) {
    const std::vector<Expr> as_ = args(node);
    // groups by exponent, in first-occurrence order
    std::vector<std::pair<Expr, std::vector<size_t>>> groups;
    auto find_group = [&](const Expr& ex) -> std::vector<size_t>* {
        for (auto& g : groups)
            if (g.first == ex) return &g.second;
        return nullptr;
    };
    for (size_t i = 0; i < as_.size(); ++i) {
        auto [b, ex] = split_pow(as_[i]);
        if (!ex) continue;
        if (auto* g = find_group(ex)) g->push_back(i);
        else groups.emplace_back(ex, std::vector<size_t>{i});
    }
    std::map<size_t, Expr> inverted;
    const size_t ngroups = groups.size();
    for (size_t gi = 0; gi < ngroups; ++gi) {
        const Expr ex = groups[gi].first;
        auto q = real_number(ex);
        if (!(q && q->is_negative_real() && !q->is_integer())) continue;
        const Expr nex = neg(ex);
        std::vector<size_t>* other = find_group(nex);
        if (!other) continue;
        std::vector<size_t> moved;
        for (size_t i : groups[gi].second)
            if (positive(args(as_[i])[0])) moved.push_back(i);
        if (moved.empty()) continue;
        other = find_group(nex);
        other->insert(other->end(), moved.begin(), moved.end());
        std::vector<size_t> left;
        for (size_t i : groups[gi].second)
            if (std::find(moved.begin(), moved.end(), i) == moved.end()) left.push_back(i);
        groups[gi].second = left;
        for (size_t i : moved) inverted[i] = pow(args(as_[i])[0], integer(node.ctx(), -1));
    }
    std::vector<bool> used(as_.size(), false);
    bool any_used = false;
    std::vector<Expr> new_factors;
    for (auto& [ex, idx] : groups) {
        std::vector<size_t> good, rest;
        for (size_t i : idx)
            if (inverted.count(i) || positive(args(as_[i])[0])) good.push_back(i);
        for (size_t i : idx)
            if (std::find(good.begin(), good.end(), i) == good.end()) rest.push_back(i);
        if (!good.empty() && rest.size() == 1) good.push_back(rest[0]);
        if (good.size() < 2) continue;
        auto base_of = [&](size_t i) {
            auto it = inverted.find(i);
            return it != inverted.end() ? it->second : args(as_[i])[0];
        };
        Expr base = base_of(good[0]);
        for (size_t t = 1; t < good.size(); ++t) base = mul(base, base_of(good[t]));
        std::vector<Expr> gf;
        for (size_t i : good) gf.push_back(as_[i]);
        const long cost = leaf_count(mul(gf[0].ctx(), gf));
        bool quotient = false;
        for (size_t i : good) quotient |= inverted.count(i) > 0;
        std::vector<Expr> candidates{distribute(base), expanded(base)};
        if (quotient) {
            Expr b2 = api_together(api_together(base));
            long mx = 0;
            for (size_t i : good) mx = std::max(mx, leaf_count(args(as_[i])[0]));
            candidates.clear();
            if (leaf_count(b2) < mx) candidates.push_back(b2);
        }
        bool have = false;
        long best_c = 0;
        Expr best_f;
        for (const Expr& b2 : candidates) {
            Expr f = pow(b2, ex);
            const long c = leaf_count(f);
            const bool ok = quotient ? c < cost - 1 : ((f.kind() != Kind::Pow || strict) ? c < cost : c <= cost);
            if (ok && (!have || c < best_c)) {
                have = true;
                best_c = c;
                best_f = f;
            }
        }
        if (!have) continue;
        for (size_t i : good) used[i] = true;
        any_used = true;
        new_factors.push_back(best_f);
    }
    if (!any_used) return node;
    std::vector<Expr> out;
    for (size_t i = 0; i < as_.size(); ++i)
        if (!used[i]) out.push_back(as_[i]);
    out.insert(out.end(), new_factors.begin(), new_factors.end());
    return mul(out.empty() ? node.ctx() : out[0].ctx(), out);
}

struct LogTerm {
    Num c;
    Expr arg;
};

std::optional<LogTerm> log_term(const Expr& t) {
    if (t.kind() == Kind::Call && call_name(t) == log_name() && args(t).size() == 1) return LogTerm{Num(1), args(t)[0]};
    if (t.kind() == Kind::Mul) {
        const auto& a = args(t);
        if (a.size() == 2 && a[0].kind() == Kind::Number) {
            auto c = real_number(a[0]);
            const Expr& g = a[1];
            if (c && g.kind() == Kind::Call && call_name(g) == log_name() && args(g).size() == 1)
                return LogTerm{*c, args(g)[0]};
        }
    }
    return std::nullopt;
}

long lc_sum(Context* c, const std::vector<Expr>& xs) { return leaf_count(add(xs.empty() ? c : xs[0].ctx(), xs)); }

Num rat_power(const Num& p, const Num& c) {  // Fraction(p) ** int(c) for an integer c
    return p.pow(fmpq_numref(c.re()));
}

// Upper bound on the bit length of prod p^c over (p, c) pairs with integer c (p a prime, c = ints or the vector).
// merge_logs forms log(prod p^c) only below kMaxLogPowerBits: a leaf count counts log(2^(2^31)) as smaller than
// 2^31 log(2), and the integer 2^(2^31) is 256 MB (fuzz f11_1231: ((pi^2/4 - 1/2)^2)^8 + log(sqrt(2)) > 1.5 GB).
constexpr double kMaxLogPowerBits = 65536.0;
bool log_power_small(const std::vector<std::pair<Num, Num>>& vec) {
    double bits = 0;
    for (const auto& [p, c] : vec) {
        const double e = std::fabs(fmpz_get_d(fmpq_numref(c.re())));
        bits += e * static_cast<double>(fmpz_bits(fmpq_numref(p.re())) + 1);
        if (bits > kMaxLogPowerBits) return false;
    }
    return true;
}

Expr merge_logs(const Expr& node, Positive& positive) {
    Context* dc = Context::default_context();
    std::vector<Expr> terms = args(node);
    std::vector<std::optional<LogTerm>> info;
    for (const Expr& t : terms) info.push_back(log_term(t));
    std::vector<size_t> rat;
    for (size_t i = 0; i < info.size(); ++i)
        if (info[i] && info[i]->arg.kind() == Kind::Number) {
            auto q = real_number(info[i]->arg);
            if (q && q->is_positive_real()) rat.push_back(i);
        }
    if (!rat.empty()) {
        // the prime vector of the rational log arguments (insertion order = first occurrence)
        std::vector<std::pair<Num, Num>> vec;
        auto bump = [&](const Num& p, const Num& d) {
            for (auto& [pp, cc] : vec)
                if (pp == p) {
                    cc = cc + d;
                    return;
                }
            vec.emplace_back(p, d);
        };
        for (size_t i : rat) {
            const Num c = info[i]->c;
            const Num q = num_of(info[i]->arg);
            for (auto& [p, k] : primes(fmpq_numref(q.re()))) bump(p, c * Num(k));
            for (auto& [p, k] : primes(fmpq_denref(q.re()))) bump(p, -(c * Num(k)));
        }
        std::vector<std::pair<Num, Num>> nz;
        for (auto& pc : vec)
            if (!pc.second.is_zero()) nz.push_back(pc);
        vec = nz;
        std::vector<Expr> others;
        for (size_t i = 0; i < terms.size(); ++i)
            if (std::find(rat.begin(), rat.end(), i) == rat.end()) others.push_back(terms[i]);
        std::vector<std::vector<Expr>> cands;
        {
            auto sorted = vec;
            std::sort(sorted.begin(), sorted.end(),
                      [](const auto& a, const auto& b) { return a.first.compare(b.first) < 0; });
            std::vector<Expr> c0;
            for (auto& [p, c] : sorted) c0.push_back(mul(py_num(dc, c), log_of(number(dc, p))));
            cands.push_back(c0);
        }
        bool all_int = !vec.empty();
        for (auto& pc : vec) all_int &= pc.second.is_integer();
        if (!vec.empty() && all_int && log_power_small(vec)) {
            Num q(1);
            for (auto& [p, c] : vec) q = q * rat_power(p, c);
            cands.push_back({log_of(py_num(dc, q))});
        } else if (!vec.empty() && !all_int) {
            fmpz_t den, g2;
            fmpz_init_set_ui(den, 1);
            fmpz_init(g2);
            for (auto& pc : vec) fmpz_lcm(den, den, fmpq_denref(pc.second.re()));
            Num g = Num(1) / Num(den);
            std::vector<std::pair<Num, Num>> ints;
            for (auto& [p, c] : vec) ints.emplace_back(p, c / g);
            // reduce(gcd, ...): a single value stays as it is (its sign too), more go through math.gcd (>= 0)
            Num gg;
            if (ints.size() == 1) {
                gg = ints[0].second;
            } else {
                fmpz_zero(g2);
                for (auto& pc : ints) fmpz_gcd(g2, g2, fmpq_numref(pc.second.re()));
                gg = Num(g2);
            }
            fmpz_clear(den);
            fmpz_clear(g2);
            if (!gg.is_zero()) {
                g = g * gg;
                for (auto& pc : ints) pc.second = pc.second / gg;
            }
            if (!gg.is_zero() && log_power_small(ints)) {
                Num q(1);
                for (auto& [p, c] : ints) q = q * rat_power(p, c);
                cands.push_back({mul(py_num(dc, g), log_of(py_num(dc, q)))});
            }
        }
        std::vector<Expr> rat_terms;
        for (size_t i : rat) rat_terms.push_back(terms[i]);
        const long base_cost = lc_sum(dc, rat_terms);
        size_t pick = 0;
        long pick_cost = 0;
        for (size_t ci = 0; ci < cands.size(); ++ci) {
            const long k = cands[ci].empty() ? 0 : lc_sum(dc, cands[ci]);
            if (ci == 0 || k < pick_cost) {
                pick = ci;
                pick_cost = k;
            }
        }
        const std::vector<Expr>& chosen = cands[pick];
        if (vec.empty() || lc_sum(dc, chosen) < base_cost || chosen.size() < rat.size()) {
            terms = others;
            terms.insert(terms.end(), chosen.begin(), chosen.end());
            info.clear();
            for (const Expr& t : terms) info.push_back(log_term(t));
        }
    }
    // logarithms of positive symbolic or constant quantities with integer coefficients
    std::vector<size_t> sym;
    for (size_t i = 0; i < info.size(); ++i)
        if (info[i] && info[i]->c.is_integer() && positive(info[i]->arg) && info[i]->arg.kind() != Kind::Number)
            sym.push_back(i);
    if (sym.size() >= 2) {
        Expr arg;
        for (size_t i : sym) {
            Expr f = pow(info[i]->arg, number(dc, info[i]->c));
            arg = arg ? mul(arg, f) : f;
        }
        std::vector<Expr> nt;
        for (size_t i = 0; i < terms.size(); ++i)
            if (std::find(sym.begin(), sym.end(), i) == sym.end()) nt.push_back(terms[i]);
        nt.push_back(log_of(arg));
        terms = nt;
    }
    Expr out = terms.empty() ? dc->zero() : add(terms[0].ctx(), terms);
    if (out == node) return node;
    return leaf_count(out) <= leaf_count(node) ? out : node;
}

// log(4) -> 2 log(2) when log(2) or another log(2^k) occurs too (powsimp._fold_log_powers)
Expr fold_log_powers(const Expr& e0) {
    Expr e = e0;
    std::vector<std::pair<Num, std::vector<std::pair<long, Expr>>>> seen_logs;  // p -> [(k, node)] in order
    std::vector<Expr> stack{e};
    ExprSet done;
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        if (!done.insert(x).second) continue;
        if (x.kind() == Kind::Call && call_name(x) == log_name() && args(x).size() == 1 &&
            args(x)[0].kind() == Kind::Number) {
            auto q = real_number(args(x)[0]);
            if (q && q->is_integer() && fmpz_cmp_ui(fmpq_numref(q->re()), 1) > 0) {
                auto pr = primes(fmpq_numref(q->re()));
                if (pr.size() == 1 && pr[0].second <= 1L << 40) {
                    const Num& p = pr[0].first;
                    const long k = pr[0].second;
                    std::vector<std::pair<long, Expr>>* ks = nullptr;
                    for (auto& sl : seen_logs)
                        if (sl.first == p) ks = &sl.second;
                    if (!ks) {
                        seen_logs.emplace_back(p, std::vector<std::pair<long, Expr>>{});
                        ks = &seen_logs.back().second;
                    }
                    bool found = false;
                    for (auto& kv : *ks)
                        if (kv.first == k) {
                            kv.second = x;
                            found = true;
                        }
                    if (!found) ks->emplace_back(k, x);
                }
            }
        }
        const Kind k = x.kind();
        if (k == Kind::Add || k == Kind::Mul || k == Kind::Pow || k == Kind::Call)
            for (const Expr& a : args(x)) stack.push_back(a);
    }
    std::vector<std::pair<Expr, Expr>> mapping;
    Context* dc = Context::default_context();
    for (auto& [p, ks] : seen_logs) {
        if (ks.size() < 2) continue;
        long g = 0;
        for (auto& kv : ks) g = std::gcd(g, kv.first);
        for (auto& [k, node] : ks) {
            if (k == g) continue;
            Expr nw = mul(integer(dc, k / g), log_of(number(dc, p.pow_si(g))));
            bool dup = false;
            for (auto& m : mapping)
                if (m.first == node) {
                    m.second = nw;
                    dup = true;
                }
            if (!dup) mapping.emplace_back(node, nw);
        }
    }
    for (auto& [old, nw] : mapping) e = replace(e, old, nw);
    return e;
}

}  // namespace

bool has_powsimp_candidates(const Expr& e) {
    auto prof = profile(e);
    if (prof) {
        static const uint32_t log_id = name_id("log");
        return prof->heads->contains(log_id) ||
               (prof->flags & (F_MUL_TWO_POWS | F_MUL_HALF_POW | F_POW_BASE_MUL | F_HALF_OF_POW)) != 0;
    }
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        if (!seen.insert(x).second) continue;
        const Kind k = x.kind();
        if (k == Kind::Call) {
            if (call_name(x) == log_name()) return true;
            for (const Expr& a : args(x)) stack.push_back(a);
        } else if (k == Kind::Mul) {
            int npow = 0;
            for (const Expr& a : args(x))
                if (a.kind() == Kind::Pow) {
                    ++npow;
                    auto q = real_number(args(a)[1]);
                    if (q && fmpz_cmp_ui(fmpq_denref(q->re()), 2) == 0) return true;
                }
            if (npow >= 2) return true;
            for (const Expr& a : args(x)) stack.push_back(a);
        } else if (k == Kind::Pow) {
            const auto& a = args(x);
            if (a[0].kind() == Kind::Mul) return true;
            if (a[0].kind() == Kind::Pow) {
                auto q = real_number(a[1]);
                if (q && is_half(*q)) return true;
            }
            for (const Expr& y : a) stack.push_back(y);
        } else if (k == Kind::Add) {
            for (const Expr& a : args(x)) stack.push_back(a);
        }
    }
    return false;
}

Expr powsimp(const Expr& e0, Oracle& oracle, bool powers, bool logs, bool strict) {
    if (!has_powsimp_candidates(e0)) return e0;
    Expr e = logs ? fold_log_powers(e0) : e0;
    Positive positive(oracle);
    ExprMap<Expr> memo;
    std::function<Expr(const Expr&)> go = [&](const Expr& x) -> Expr {
        auto it = memo.find(x);
        if (it != memo.end()) return it->second;
        Expr y = x;
        const Kind k = x.kind();
        if ((k == Kind::Add || k == Kind::Mul || k == Kind::Pow || k == Kind::Call) && !args(x).empty()) {
            const std::vector<Expr> xs = args(x);
            std::vector<Expr> nw;
            nw.reserve(xs.size());
            bool changed = false;
            for (const Expr& a : xs) {
                nw.push_back(go(a));
                changed |= nw.back() != a;
            }
            if (changed) y = from_args(x, nw);
        }
        if (y.kind() == Kind::Pow && powers) y = sqrt_abs(spread_base(y), oracle);
        else if (y.kind() == Kind::Mul && powers) y = absorb(merge_product(y, positive, strict), positive);
        else if (y.kind() == Kind::Add && logs) y = merge_logs(y, positive);
        memo.emplace(x, y);
        return y;
    };
    return go(e);
}

}  // namespace wolfsymb::simp
