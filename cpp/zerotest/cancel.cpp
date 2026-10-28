// Equivalence cancellation in sums: simpsearch.cancel_sums, _cancel_node, _sum_value, _TermBalls, _sign and _sign_of in
// C++ (see cancel.hpp). The traversal, the subset order (itertools.combinations), the test counter, the clock checks
// and the floating-point ball sums follow the Python reference exactly, so the result is the same expression.
#include "zerotest/cancel.hpp"

#include <chrono>
#include <cmath>
#include <deque>
#include <map>
#include <set>
#include <unordered_set>

#include "core/deadline.hpp"
#include "expr/ops.hpp"
#include "numeric/eval.hpp"
#include "poly/poly.hpp"
#include "zerotest/zerotest.hpp"

#pragma clang fp contract(off)

namespace wolfsymb::zt {

namespace {

struct SearchClock {
    Clock::time_point end;
    double left() const { return std::chrono::duration<double>(end - Clock::now()).count(); }
    bool expired() const { return left() <= 0; }
};

bool zero_proof(const Expr& d, double seconds) { return proved_zero(d, std::max(0.05, seconds)); }

using BallOpt = std::optional<std::tuple<double, double, double>>;

class TermBalls {
public:
    explicit TermBalls(const Expr& node) {
        syms_ = symbols_by_name(free_symbols(node));
        ok_ = syms_.empty() || generic_point(syms_, 0, point_);
    }
    const BallOpt& ball(const Expr& t) {
        for (auto& [k, v] : balls_)
            if (k == t) return v;
        BallOpt got;
        if (ok_) {
            try {
                BallDoubles v = evaluate_arb_doubles(point_.empty() ? t : substitute(t, point_), 15);
                if (v.certified && v.radius == v.radius && v.real_d == v.real_d && v.imag_d == v.imag_d &&
                    v.radius != INFINITY)
                    got = std::make_tuple(v.real_d, v.imag_d, v.radius);
            }
            ZT_CATCH_ALL(got.reset())
        }
        balls_.emplace_back(t, got);
        return balls_.back().second;
    }
    bool nonzero(const std::vector<Expr>& sub) {
        double re = 0.0, im = 0.0, rad = 0.0, mag = 0.0;
        for (auto& t : sub) {
            const auto& b = ball(t);
            if (!b) return false;
            auto [b0, b1, b2] = *b;
            re += b0;
            im += b1;
            rad += b2;
            double m = std::fabs(b0) + std::fabs(b1);
            mag += m;
        }
        double k = 1e-15 * (double)(sub.size() + 2);
        double slack = k * mag;
        rad += slack;
        return std::max(std::fabs(re), std::fabs(im)) > 2 * rad && (re != 0 || im != 0);
    }

private:
    std::vector<Expr> syms_;
    bool ok_ = false;
    ExprMap<Expr> point_;
    std::deque<std::pair<Expr, BallOpt>> balls_;   // a node has at most 10 terms; references stay valid
};

// heads(e) is known (no reserved node kind) and within _UNSIGNED_HEADS
bool unsigned_heads(const Expr& e, bool& known) {
    static const char* ok[] = {"sin", "cos", "tan", "sinh", "cosh", "tanh", "exp", "log"};
    bool reserved = false;
    bool other = any_node(e, [&](const Node* x) {
        switch (x->kind) {
            case Kind::Number: case Kind::Constant: case Kind::Symbol: case Kind::Add: case Kind::Mul: case Kind::Pow:
                return false;
            case Kind::Call: {
                const std::string& n = static_cast<const CallNode*>(x)->head->name;
                for (const char* w : ok)
                    if (n == w) return false;
                return true;
            }
            default:
                reserved = true;
                return true;
        }
    });
    known = !reserved;
    return !other;
}

int sign_of(const Expr& e, const Facts& facts) {
    if (e.kind() == Kind::Symbol) {
        if (!as<SymbolNode>(e).assumptions && facts.residual.empty() && !facts.table.count(e)) return kSignNone;
        return search_sign(e, facts);
    }
    if (!is_number(e) && facts.residual.empty()) {
        bool known;
        if (unsigned_heads(e, known) && known) {
            std::vector<Expr> syms = free_symbols(e);
            bool all_free = !syms.empty();
            for (auto& s : syms)
                if (as<SymbolNode>(s).assumptions || facts.table.count(s)) { all_free = false; break; }
            if (all_free) return kSignNone;
        }
    }
    return search_sign(e, facts);
}

struct Canceller {
    const Facts& facts;
    const CancelLimits& lim;
    CancelHooks& hooks;
    SearchClock clock;
    int tests = 0;
    ExprMap<Expr> memo;

    int memo_sign(const Expr& t) {
        int v;
        if (hooks.sign_get(t, v)) return v;
        v = sign_of(t, facts);
        hooks.sign_set(t, v);
        return v;
    }

    // _sum_value(terms, ..., step, nonzero): a proved smaller equal value of the sum, or a null Expr
    Expr sum_value(const std::vector<Expr>& terms, const Expr& d, double step, bool nonzero, bool forms_possible) {
        Context* c = terms[0].ctx();
        if (!nonzero && zero_proof(d, std::min(step, clock.left()))) return integer(c, 0);
        if (clock.expired()) return Expr();
        if (forms_possible && has_head_in(d, {"beta", "pochhammer", "factorial", "binomial", "erfc", "erf", "abs"})) {
            Expr v = hooks.forms(d);
            if (v) return v;
        }
        if (terms.size() == 2) {
            const Expr& a = terms[0];
            const Expr& b = terms[1];
            int sa = memo_sign(a);
            int sb = sa == kSignNone ? kSignNone : memo_sign(b);
            // sign 0 also stands for "unknown" (simpsearch._real_radicals stores 0): 0 == -0 is not opposite signs
            if (sa != kSignNone && sb != kSignNone && sa != 0 && sa == -sb && !clock.expired()) {
                Expr diff2 = sub(mul(a, a), mul(b, b));
                if (zero_proof(expand(diff2), std::min(step, clock.left())) ||
                    zero_proof(diff2, std::min(step, clock.left())))
                    return integer(c, 0);
            }
        }
        return Expr();
    }

    Expr cancel_node(const Expr& node) {
        Context* c = node.ctx();
        std::vector<Expr> terms = pargs(node);
        TermBalls balls(node);
        // the heads of a subset sum are among those of the node: no normalising form there, none in any subset
        bool forms_node = has_head_in(node, {"beta", "pochhammer", "factorial", "binomial", "erfc", "erf", "abs"});
        bool changed = true;
        while (changed && terms.size() >= 2 && !clock.expired()) {
            changed = false;
            size_t top = std::min<size_t>((size_t)lim.subset, terms.size());
            for (size_t size = 2; size <= top && !changed; ++size) {
                // itertools.combinations(range(n), size) in lexicographic order
                std::vector<size_t> idx(size);
                for (size_t i = 0; i < size; ++i) idx[i] = i;
                size_t n = terms.size();
                while (true) {
                    if (tests >= lim.max_tests || clock.expired()) return add(c, terms);
                    std::vector<Expr> sub;
                    for (size_t i : idx) sub.push_back(terms[i]);
                    Expr d = add(c, sub);
                    bool skip = size > 2 && free_symbols(d).empty();
                    if (!skip) {
                        ++tests;
                        bool nz = balls.nonzero(sub);
                        Expr v = sum_value(sub, d, 0.4, nz, forms_node);
                        if (v) {
                            std::vector<Expr> rest;
                            for (size_t i = 0; i < n; ++i)
                                if (std::find(idx.begin(), idx.end(), i) == idx.end()) rest.push_back(terms[i]);
                            if (!is_zero_expr(v)) rest.push_back(v);
                            terms = std::move(rest);
                            changed = true;
                            break;
                        }
                    }
                    // next combination
                    long i = (long)size - 1;
                    while (i >= 0 && idx[i] == i + n - size) --i;
                    if (i < 0) break;
                    ++idx[i];
                    for (size_t j = i + 1; j < size; ++j) idx[j] = idx[j - 1] + 1;
                }
            }
        }
        if (terms.empty()) return integer(c, 0);
        return add(c, terms);
    }

    Expr go(const Expr& x) {
        auto it = memo.find(x);
        if (it != memo.end()) return it->second;
        Expr out = x;
        if (has_args(x) && inner_kind(x)) {
            // a node whose arguments are unchanged is its own rebuild (L0 is the identity on its output)
            std::vector<Expr> args = pargs(x), kids;
            bool changed = false;
            for (auto& a : args) {
                kids.push_back(go(a));
                changed = changed || kids.back() != a;
            }
            if (changed) out = from_args(x, kids);
        }
        if (out.kind() == Kind::Add) {
            size_t n = pargs(out).size();
            if (n >= 2 && n <= 10) out = cancel_node(out);
        }
        memo[x] = out;
        return out;
    }
};

}  // namespace

void clear_cancel_caches() {}

int search_sign(const Expr& e, const Facts& facts) {
    if (is_number(e)) {
        const Num& v = num_of(e);
        if (!v.is_real()) return kSignNone;
        int s = fmpq_sgn(v.re());
        return s > 0 ? 1 : s < 0 ? -1 : kSignNone;
    }
    try {
        Context* c = e.ctx();
        Expr z = integer(c, 0);
        if (facts.ask(call(c->builtin(Builtin::Lt), {z, e}, c)) == Tri::True) return 1;
        if (facts.ask(call(c->builtin(Builtin::Lt), {e, z}, c)) == Tri::True) return -1;
    }
    ZT_CATCH_ALL((void)0)
    if (e.kind() == Kind::Mul) {
        int s = 1;
        for (auto& a : pargs(e)) {
            int t = search_sign(a, facts);
            if (t == kSignNone) return kSignNone;
            s *= t;
        }
        return s;
    }
    if (e.kind() == Kind::Pow) {
        const Expr& b = as<PowNode>(e).base;
        const Expr& k = as<PowNode>(e).exp;
        int sb = search_sign(b, facts);
        if (sb == 1 && is_number(k)) return 1;
        if (sb != kSignNone && is_number(k)) {
            const Num& v = num_of(k);
            if (!v.is_real()) throw Fallback("to_python of a complex exponent");
            if (v.is_integer()) return fmpz_is_odd(fmpq_numref(v.re())) ? sb : 1;
        }
        return kSignNone;
    }
    if (e.kind() == Kind::Add) {
        bool all_pos = true, all_neg = true;
        for (auto& a : pargs(e)) {
            int s = search_sign(a, facts);
            all_pos = all_pos && s == 1;
            all_neg = all_neg && s == -1;
        }
        if (all_pos) return 1;
        if (all_neg) return -1;
    }
    return kSignNone;
}

// Some sum of 2..10 arguments (Python's args view: the terms and a nonzero constant) occurs in e.
static bool has_candidate_sum(const Expr& e) {
    std::vector<const Node*> stack{e.get()};
    std::unordered_set<const Node*> seen;
    while (!stack.empty()) {
        const Node* x = stack.back();
        stack.pop_back();
        if (!seen.insert(x).second) continue;
        switch (x->kind) {
            case Kind::Add: {
                auto* a = static_cast<const AddNode*>(x);
                size_t n = a->terms.size() + (a->constant.is_zero() ? 0 : 1);
                if (n >= 2 && n <= 10) return true;
                for (auto& t : a->terms) stack.push_back(t.get());
                break;
            }
            case Kind::Mul:
                for (auto& f : static_cast<const MulNode*>(x)->factors) stack.push_back(f.get());
                break;
            case Kind::Pow:
                stack.push_back(static_cast<const PowNode*>(x)->base.get());
                stack.push_back(static_cast<const PowNode*>(x)->exp.get());
                break;
            case Kind::Call:
                for (auto& a : static_cast<const CallNode*>(x)->args) stack.push_back(a.get());
                break;
            default:
                break;
        }
    }
    return false;
}

Expr cancel_sums(const Expr& e, const Facts& facts, const CancelLimits& lim, CancelHooks& hooks) {
    if (e.ctx() != Context::default_context()) throw Fallback("context");
    if (!has_candidate_sum(e)) return e;   // every node is its own rebuild
    Canceller c{facts, lim, hooks, SearchClock{}, 0, {}};
    c.clock.end = Clock::now() + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(lim.seconds_left));
    return c.go(e);
}

}  // namespace wolfsymb::zt
