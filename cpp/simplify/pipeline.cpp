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
