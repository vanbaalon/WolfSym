#include "simplify/pipeline.hpp"

#include <algorithm>
#include <queue>
#include <stdexcept>
#include <tuple>

#include "simplify/kernel_api.hpp"
#include "simplify/rules_db.hpp"
#include "tools/tools.hpp"

namespace wolfsymb::simp {

namespace {

bool is_inner(Kind k) { return k == Kind::Add || k == Kind::Mul || k == Kind::Pow || k == Kind::Call; }

// simpsearch._sqrt_term: c * sqrt(u) with a rational c (as the reference tests it: a two-argument product whose first
// argument is a number, then a power with exponent 1/2 of a non-number)
bool is_sqrt_term(const Expr& t0) {
    Expr t = t0;
    if (t.kind() == Kind::Mul) {
        const auto& a = args(t);
        if (a.size() == 2 && a[0].kind() == Kind::Number) t = a[1];
    }
    if (t.kind() != Kind::Pow) return false;
    const auto& a = args(t);
    return a[1] == t.ctx()->half() && a[0].kind() != Kind::Number;
}

}  // namespace

bool two_roots(const Expr& e) {
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        if (seen.count(x) || args(x).empty()) continue;
        seen.insert(x);
        if (x.kind() == Kind::Add) {
            int n = 0;
            for (const Expr& t : args(x)) n += is_sqrt_term(t);
            if (n >= 2) return true;
        }
        if (is_inner(x.kind()))
            for (const Expr& a : args(x)) stack.push_back(a);
    }
    return false;
}

Expr extend_core(const Expr& e, Oracle& oracle, const std::function<Expr(const Expr&)>& search0,
                 const ExtendLimits& lim, Clock& clock, bool rules_on, bool equivalence, const TidyHooks& th,
                 std::vector<std::pair<std::string, Expr>>* trace) {
    static const HeadSet* polylog = heads_of_names({"polyLog"});
    ExprMap<Expr> searched, tidied;
    std::function<Expr(const Expr&)> search = [&](const Expr& x) -> Expr {
        auto it = searched.find(x);
        if (it != searched.end()) return it->second;
        Expr got = search0(x);
        searched.emplace(x, got);
        return got;
    };
    auto tidy = [&](const Expr& x0) -> Expr {
        auto it = tidied.find(x0);
        if (it != tidied.end()) return it->second;
        Expr x = x0;
        if (equivalence) {
            Expr y = th.cancel_sums(x, search);
            if (y != x) x = clock.expired() ? y : search(y);
            if (two_roots(x)) {
                Expr y2 = th.radical_pairs(x, search);
                if (y2 != x) {
                    y2 = clock.expired() ? y2 : search(y2);
                    if (leaf_count(y2) < leaf_count(x)) x = y2;
                }
            }
            if (has_heads(x, polylog)) {
                Expr y3 = th.polylog_normal_form(x);
                if (y3 && y3 != x) {
                    y3 = clock.expired() ? y3 : search(y3);
                    if (leaf_count(y3) < leaf_count(x)) x = y3;
                }
            }
        }
        tidied.emplace(x0, x);
        return x;
    };
    Expr start = tidy(e);
    Expr best = start;
    long best_cost = leaf_count(start);
    if (!rules_on || best_cost <= 1 || clock.expired()) return best;
    using Item = std::tuple<long, long, Expr>;
    auto cmp = [](const Item& a, const Item& b) {
        if (std::get<0>(a) != std::get<0>(b)) return std::get<0>(a) > std::get<0>(b);
        return std::get<1>(a) > std::get<1>(b);
    };
    std::priority_queue<Item, std::vector<Item>, decltype(cmp)> heap(cmp);
    heap.emplace(best_cost, 0, start);
    ExprSet seen{start};
    long counter = 1, expanded = 0;
    while (!heap.empty() && expanded < lim.max_states && !clock.expired()) {
        Expr cur = std::get<2>(heap.top());
        heap.pop();
        ++expanded;
        for (auto& [name, cand] : rule_moves(cur, oracle, lim.max_moves)) {
            if (clock.expired()) break;
            Expr nxt = tidy(search(cand));
            if (!seen.insert(nxt).second) continue;
            const long c = leaf_count(nxt);
            if (c < best_cost) {
                best = nxt;
                best_cost = c;
                if (trace) trace->emplace_back("rule:" + name, nxt);
                if (c <= 1) return best;
            }
            if (c <= best_cost + 40) heap.emplace(c, counter++, nxt);
        }
    }
    return best;
}

std::pair<bool, bool> scan(const Expr& e, const HeadSet* gamma_heads) {
    auto prof = profile(e);
    if (prof) return {(prof->flags & F_FRAC_EXP) != 0, !prof->heads->disjoint(*gamma_heads)};
    bool rad = false, gam = false;
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        if (!seen.insert(x).second) continue;
        const Kind k = x.kind();
        if (k == Kind::Pow) {
            if (!rad) {
                const Expr& ex = args(x)[1];
                if (ex.kind() == Kind::Number) {
                    auto q = real_number(ex);
                    if (q) rad = !q->is_integer();
                }
            }
            for (const Expr& a : args(x)) stack.push_back(a);
        } else if (k == Kind::Call) {
            if (gamma_heads->contains(call_name_id(x))) gam = true;
            for (const Expr& a : args(x)) stack.push_back(a);
        } else if (k == Kind::Add || k == Kind::Mul) {
            for (const Expr& a : args(x)) stack.push_back(a);
        }
        if (rad && gam) break;
    }
    return {rad, gam};
}

// A power the denesting and numeric rationalising passes (denest.simplify_pass, rationalize="numeric") can act on.
// Both passes only change closed numeric algebraic subexpressions (denest.from_expr: numbers, sums, products and
// powers of them; a symbol, constant or call makes it None): denest rewrites a fractional power (denominator 2..6) of
// a closed base that is not a rational; _rationalize rewrites a closed node with a negative power whose base is not a
// rational, or a negative fractional power of a rational. Anything else is returned unchanged, so a power outside these
// shapes lets the passes be skipped. The test below is a superset: base free of symbols, constants and calls, and
//   exponent not an integer: base not a real number (any base for a negative exponent);
//   negative integer exponent: base not a real number.
bool radical_pass_possible(const Expr& e) {
    ExprMap<bool> closed;   // the node is built from numbers, sums, products and powers only
    std::function<bool(const Expr&)> is_closed = [&](const Expr& x) -> bool {
        const Kind k = x.kind();
        if (k == Kind::Number) return true;
        if (k != Kind::Add && k != Kind::Mul && k != Kind::Pow) return false;
        auto it = closed.find(x);
        if (it != closed.end()) return it->second;
        bool ok = true;
        for (const Expr& a : args(x))
            if (!is_closed(a)) { ok = false; break; }
        closed.emplace(x, ok);
        return ok;
    };
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        const Kind k = x.kind();
        if (k != Kind::Add && k != Kind::Mul && k != Kind::Pow && k != Kind::Call) continue;
        if (!seen.insert(x).second) continue;
        if (k == Kind::Pow) {
            const auto& a = args(x);
            const Expr& base = a[0];
            const Expr& ex = a[1];
            if (ex.kind() == Kind::Number && is_closed(base)) {
                const Num& q = num_of(ex);
                const bool base_real_number = base.kind() == Kind::Number && num_of(base).is_real();
                if (!q.is_real()) return true;
                if (q.is_integer()) {
                    if (q.is_negative_real() && !base_real_number) return true;
                } else if (q.is_negative_real() || !base_real_number) {
                    return true;
                }
            }
        }
        for (const Expr& a : args(x)) stack.push_back(a);
    }
    return false;
}

// A number leaf with a nonzero imaginary part occurs in e (the trig stage treats exp of such an argument as a circular
// function).
bool has_complex_number(const Expr& e) {
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        const Kind k = x.kind();
        if (k == Kind::Number) {
            if (!num_of(x).is_real()) return true;
            continue;
        }
        if (k != Kind::Add && k != Kind::Mul && k != Kind::Pow && k != Kind::Call) continue;
        if (!seen.insert(x).second) continue;
        for (const Expr& a : args(x)) stack.push_back(a);
    }
    return false;
}

bool refine_needed(const Expr& e) {
    static const HeadSet* refine_heads = heads_of_names(
        {"abs", "conjugate", "re", "im", "log", "lt", "le", "eq", "ne", "and", "or", "not", "element"});
    auto prof = profile(e);
    if (prof) return !prof->heads->disjoint(*refine_heads) || (prof->flags & F_HALF_OF_POW) != 0;
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        if (!seen.insert(x).second) continue;
        const Kind k = x.kind();
        if (k == Kind::Call) {
            if (refine_heads->contains(call_name_id(x))) return true;
            for (const Expr& a : args(x)) stack.push_back(a);
        } else if (k == Kind::Pow) {
            const auto& a = args(x);
            if (a[1] == Context::default_context()->half() && a[0].kind() == Kind::Pow) return true;
            for (const Expr& y : a) stack.push_back(y);
        } else if (k == Kind::Add || k == Kind::Mul) {
            for (const Expr& a : args(x)) stack.push_back(a);
        }
    }
    return false;
}

namespace {
// add/mul/integer-power structure over plain symbols and numbers, at least one symbol (no assumption flag): the facts
// of an empty assumption set prove nothing about such an expression (it is not real, not positive, not nonnegative).
bool plain_symbolic(const Expr& e, bool& has_symbol, int& budget) {
    if (--budget < 0) return false;
    switch (e.kind()) {
        case Kind::Number: return true;
        case Kind::Symbol:
            has_symbol = true;
            return as<SymbolNode>(e).assumptions == 0;
        case Kind::Add:
            for (const Expr& t : as<AddNode>(e).terms)
                if (!plain_symbolic(t, has_symbol, budget)) return false;
            return true;
        case Kind::Mul:
            for (const Expr& t : as<MulNode>(e).factors)
                if (!plain_symbolic(t, has_symbol, budget)) return false;
            return true;
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            return is_integer_number(p.exp) && plain_symbolic(p.base, has_symbol, budget);
        }
        default: return false;
    }
}
bool plain_symbolic_arg(const Expr& e) {
    bool has = false;
    int budget = 200;
    return plain_symbolic(e, has, budget) && has;
}
}  // namespace

// assumptions._refine cannot change e when there are no facts (see refine_needed_plain in pipeline.hpp). The rules of
// _refine and why none fires: abs(a) needs a >= 0 or a <= 0 proved; log(exp(z)) needs real(z); log of a product needs every
// factor positive; log(b^p) needs b positive; sqrt(u^2) needs real(u) (non-integer powers are left to _refine); conjugate, re, im and the relations ask the facts
// about their argument. For a rational function a of plain symbols the facts prove none of these.
bool refine_needed_plain(const Expr& e) {
    static const HeadSet* always = heads_of_names({"conjugate", "re", "im", "lt", "le", "eq", "ne", "and", "or", "not", "element"});
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        if (!seen.insert(x).second) continue;
        const Kind k = x.kind();
        if (k == Kind::Symbol) {
            if (as<SymbolNode>(x).assumptions) return true;
        } else if (k == Kind::Call) {
            if (always->contains(call_name_id(x))) return true;
            const std::string& nm = call_name(x);
            if (nm == "abs") {
                if (args(x).size() != 1 || !plain_symbolic_arg(args(x)[0])) return true;
            } else if (nm == "log") {
                if (args(x).size() != 1) return true;
                const Expr& a = args(x)[0];
                if (a.kind() == Kind::Call && call_name(a) == "exp") {
                    if (args(a).size() != 1 || !plain_symbolic_arg(args(a)[0])) return true;
                } else if (!plain_symbolic_arg(a)) {
                    return true;
                }
            }
            for (const Expr& a : args(x)) stack.push_back(a);
        } else if (k == Kind::Pow) {
            // _refine rebuilds every node: a power with a symbolic or fractional exponent may be re-normalised by it
            // ((sqrt(pi))^y -> pi^(y/2)), so only integer powers are left alone
            const auto& a = args(x);
            if (!is_integer_number(a[1])) return true;
            for (const Expr& y : a) stack.push_back(y);
        } else if (k == Kind::Add || k == Kind::Mul) {
            for (const Expr& a : args(x)) stack.push_back(a);
        }
    }
    return false;
}

int shape(const Expr& e) {
    static const HeadSet* trig = heads_of_names(
        {"sin", "cos", "tan", "cot", "sec", "csc", "sinh", "cosh", "tanh", "coth", "sech", "csch"});
    auto prof = profile(e);
    if (prof && !(prof->flags & F_CPLX_EXP)) {
        if ((prof->flags & F_NONINT_EXP) || !prof->heads->subset_of(*trig)) return 0;
        return prof->heads->empty() ? 1 : 2;
    }
    int kind = 1;
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        if (!seen.insert(x).second) continue;
        const Kind k = x.kind();
        if (k == Kind::Number || k == Kind::Symbol || k == Kind::Constant) continue;
        if (k == Kind::Pow) {
            const Expr& ex = args(x)[1];
            if (ex.kind() != Kind::Number) return 0;
            if (!num_of(ex).is_real()) return 3;   // Fraction(ex.to_python()) raises TypeError
            if (!num_of(ex).is_integer()) return 0;
        } else if (k == Kind::Call) {
            if (!trig->contains(call_name_id(x))) return 0;
            kind = 2;
        } else if (k != Kind::Add && k != Kind::Mul) {
            return 0;
        }
        for (const Expr& a : args(x)) stack.push_back(a);
    }
    return kind;
}

bool is_polynomial(const Expr& e) {
    std::vector<Expr> stack{e};
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        if (x.kind() == Kind::Pow) {
            const Expr& ex = args(x)[1];
            auto q = real_number(ex);
            if (!q) throw std::invalid_argument("not a real number");
            if (q->is_negative_real()) return false;
        }
        for (const Expr& a : args(x)) stack.push_back(a);
    }
    return true;
}

std::optional<Expr> fast_path_rational(const Expr& e) {
    Expr best;
    try {
        Expr c = api_together(e);
        if (!is_polynomial(c)) return std::nullopt;
        best = c;
        if (leaf_count(c) > 3) {   // leaf count <= 3: only an atom is smaller, and expand/factor of c is no atom
            Expr ex = api_expand(c);
            Expr fa = api_factor(c);
            for (const Expr& cand : {ex, fa})
                if (leaf_count(cand) < leaf_count(best)) best = cand;
        }
    } catch (const std::exception& ex) {
        rethrow_if_fatal(ex);
        return std::nullopt;
    }
    // a polynomial this small cannot be improved by Horner/collect forms (which the search would still try)
    if (leaf_count(best) <= std::min(5L, leaf_count(e))) return best;
    return std::nullopt;
}

}  // namespace wolfsymb::simp
