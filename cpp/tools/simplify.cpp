#include "tools/simplify.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iterator>
#include <map>
#include <optional>
#include <queue>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

#include "core/deadline.hpp"
#include "expr/ops.hpp"
#include "poly/factor_product.hpp"
#include "poly/poly.hpp"
#include "rewrite/egraph.hpp"
#include "tools/apart_fast.hpp"
#include "tools/rewrite.hpp"
#include "tools/tools.hpp"

namespace wolfsymb {

double measure(const Expr& e, const std::string& name) {
    if (name == "leaf_count") return (double)leaf_count(e);
    Stats s = stats(e);
    if (name == "term_count") return (double)s.term_count;
    if (name == "tree_size") return s.tree_size;
    if (name == "dag_size") return (double)s.unique_nodes;
    if (name == "depth") return (double)s.depth;
    throw UnsupportedDomainError("simplify: unknown measure '" + name + "'");
}

namespace {

void check_move(const Action& a) {
    // Only value-preserving operations: numerator/denominator are not moves.
    static const char* kMoves[] = {"expand", "together", "cancel", "factor", "factor_terms",
                                   "apart", "collect", "merge_terms", "assumptions",
                                   "trig_sin", "trig_cos", "trig_sinh", "trig_cosh"};
    auto is_move = [&](const std::string& op) {
        return std::find(std::begin(kMoves), std::end(kMoves), op) != std::end(kMoves);
    };
    if (!is_move(a.op) || (a.op == "merge_terms" && (a.inner_op == "merge_terms" || !(a.inner_op.empty() || is_move(a.inner_op)))))
        throw UnsupportedDomainError("simplify: '" + a.op + "' is not a simplification move");
}

Expr move_value(const Expr& target, const Action& a) {
    if (a.op == "merge_terms") return merge_terms(target, a.indices, a.inner_op.empty() ? "together" : a.inner_op, a.var);
    return apply_op(target, a.op, a.var);
}

}  // namespace

Expr apply_action(const Expr& e, const Action& a) {
    check_move(a);
    Expr target = subexpr_at(e, a.path);
    return replace_at(e, a.path, move_value(target, a));
}

namespace {

// Per-search caches. Every entry is a deterministic function of hash-consed nodes (and of the
// move), so reusing it across the states of one search changes the time, never a result: the
// states, their order and the answer are those of the uncached search. The states of a search
// share most of their subtrees, so most proposals and moves repeat on the same nodes.
struct NodeInfo {
    uint8_t flags = 0;              // kAssume | kTrig | kHyper anywhere in the subtree
    bool has_flags = false, has_args = false, has_local = false, has_gens = false;
    long gens = -1;                 // interned generator set (collect_gens, rational mode)
    std::vector<Action> local;      // this node's own proposals (empty path)
    std::vector<Expr> args;         // args_view(node)
};
constexpr uint8_t kAssume = 1, kTrig = 2, kHyper = 4;

struct MoveKey {
    Expr target, var;
    std::string op, inner;
    std::vector<int> indices;
    long gens = -1;
    bool operator==(const MoveKey& o) const {
        return target == o.target && var == o.var && op == o.op && inner == o.inner && indices == o.indices && gens == o.gens;
    }
};
struct MoveKeyHash {
    size_t operator()(const MoveKey& k) const {
        size_t h = std::hash<const void*>()(k.target.get());
        auto mix = [&](size_t v) { h ^= v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2); };
        mix(std::hash<const void*>()(k.var.get()));
        mix(std::hash<std::string>()(k.op));
        mix(std::hash<std::string>()(k.inner));
        for (int i : k.indices) mix((size_t)i);
        mix((size_t)k.gens);
        return h;
    }
};
struct MoveResult {
    Expr value;       // empty: the move does not apply (it threw)
    bool length = false;
};

struct SearchCache {
    ExprMap<NodeInfo> nodes;
    ExprMap<bool> fractional;                 // !is_one(denominator(t))
    ExprMap<std::vector<Expr>> symbols;       // free_symbols(t)
    std::unordered_map<MoveKey, MoveResult, MoveKeyHash> moves;
    std::unordered_map<MoveKey, std::pair<std::pair<Expr, Expr>, bool>, MoveKeyHash> fractions;
    std::unordered_map<MoveKey, Expr, MoveKeyHash> rebuilt;   // (node, {index}, new child) -> from_args
    ExprMap<long> leaves;

    // Generator sets, interned: gens(t) is the set collect_gens(t, Mode::Rational) builds in poly.cpp
    // (symbols, constants, calls, and powers with a non-integer exponent or a numeric base).
    std::map<std::vector<const Node*>, long> gen_ids;
    std::vector<bool> gen_simple;   // only symbols, constants and calls other than exp
    std::vector<std::vector<const Node*>> gen_sets;

    long intern(std::vector<const Node*> g) {
        auto it = gen_ids.find(g);
        if (it != gen_ids.end()) return it->second;
        bool simple = true;
        for (const Node* n : g) {
            Expr x(n);
            if (x.kind() == Kind::Call ? as<CallNode>(x).head->builtin == Builtin::Exp
                                       : !(x.kind() == Kind::Symbol || x.kind() == Kind::Constant))
                simple = false;
        }
        long id = (long)gen_sets.size();
        gen_sets.push_back(g);
        gen_simple.push_back(simple);
        gen_ids.emplace(std::move(g), id);
        return id;
    }

    long gens(const Expr& root) {
        auto done = [&](const Expr& n) { auto it = nodes.find(n); return it != nodes.end() && it->second.has_gens; };
        if (done(root)) return nodes.at(root).gens;
        auto kids_of = [](const Expr& n) -> std::vector<Expr> {
            switch (n.kind()) {
                case Kind::Add: return as<AddNode>(n).terms;
                case Kind::Mul: return as<MulNode>(n).factors;
                case Kind::Pow: {
                    auto& p = as<PowNode>(n);
                    if (!is_integer_number(p.exp) || is_number(p.base)) return {};
                    return {p.base};
                }
                default: return {};
            }
        };
        std::vector<std::pair<Expr, bool>> stack{{root, false}};
        while (!stack.empty()) {
            auto [n, expanded] = stack.back();
            stack.pop_back();
            if (done(n)) continue;
            std::vector<Expr> kids = kids_of(n);
            if (!expanded) {
                stack.push_back({n, true});
                for (const Expr& k : kids)
                    if (!done(k)) stack.push_back({k, false});
                continue;
            }
            std::vector<const Node*> g;
            Kind k = n.kind();
            bool atom = k == Kind::Pow ? kids.empty() : !(k == Kind::Number || k == Kind::Add || k == Kind::Mul);
            if (atom) {
                g.push_back(n.get());
            } else {
                for (const Expr& c : kids) {
                    const auto& cg = gen_sets[nodes.at(c).gens];
                    std::vector<const Node*> u;
                    std::set_union(g.begin(), g.end(), cg.begin(), cg.end(), std::back_inserter(u));
                    g.swap(u);
                }
            }
            long id = intern(std::move(g));
            NodeInfo& i = nodes[n];
            i.gens = id;
            i.has_gens = true;
        }
        return nodes.at(root).gens;
    }

    bool has_denominator(const Expr& t) {
        auto it = fractional.find(t);
        if (it == fractional.end()) it = fractional.emplace(t, !integral_polynomial(t) && !is_one(denominator(t))).first;
        return it->second;
    }

    // A polynomial in its atoms with integer coefficients (no negative power, no fraction or non-real number
    // outside the atoms): its fraction (poly.cpp: canonical form, content moved out) has denominator 1.
    static bool integral_polynomial(const Expr& t) {
        auto integral = [](const Num& v) { return v.is_integer(); };
        std::vector<Expr> stack{t};
        while (!stack.empty()) {
            Expr n = stack.back();
            stack.pop_back();
            switch (n.kind()) {
                case Kind::Number:
                    if (!integral(num_of(n))) return false;
                    break;
                case Kind::Add: {
                    auto& a = as<AddNode>(n);
                    if (!integral(a.constant)) return false;
                    for (auto& c : a.coeffs)
                        if (!integral(c)) return false;
                    for (auto& x : a.terms) stack.push_back(x);
                    break;
                }
                case Kind::Mul: {
                    auto& m = as<MulNode>(n);
                    if (!integral(m.coeff)) return false;
                    for (auto& x : m.factors) stack.push_back(x);
                    break;
                }
                case Kind::Pow: {
                    auto& p = as<PowNode>(n);
                    if (!is_integer_number(p.exp) || is_number(p.base)) break;   // an atom (collect_gens)
                    if (num_of(p.exp).is_negative_real()) return false;
                    stack.push_back(p.base);
                    break;
                }
                default: break;   // symbols, constants, calls: atoms
            }
        }
        return true;
    }
    const std::vector<Expr>& free_syms(const Expr& t) {
        auto it = symbols.find(t);
        if (it == symbols.end()) it = symbols.emplace(t, free_symbols(t)).first;
        return it->second;
    }

    // Subtree flags, as the original single postorder pass computed them for the whole expression.
    uint8_t flags(const Expr& root) {
        if (auto it = nodes.find(root); it != nodes.end() && it->second.has_flags) return it->second.flags;
        std::vector<std::pair<Expr, bool>> stack{{root, false}};
        auto done = [&](const Expr& n) { auto it = nodes.find(n); return it != nodes.end() && it->second.has_flags; };
        while (!stack.empty()) {
            auto [n, expanded] = stack.back();
            stack.pop_back();
            if (done(n)) continue;
            std::vector<Expr> kids = children(n);
            if (!expanded) {
                stack.push_back({n, true});
                for (const Expr& k : kids)
                    if (!done(k)) stack.push_back({k, false});
                continue;
            }
            uint8_t f = 0;
            if (n.kind() == Kind::Symbol && as<SymbolNode>(n).assumptions) f |= kAssume;
            if (n.kind() == Kind::Pow && as<PowNode>(n).base.kind() == Kind::Call && is_integer_number(as<PowNode>(n).exp)) {
                Builtin b = as<CallNode>(as<PowNode>(n).base).head->builtin;
                if (b == Builtin::Sin || b == Builtin::Cos) f |= kTrig;
                if (b == Builtin::Sinh || b == Builtin::Cosh) f |= kHyper;
            }
            if (n.kind() == Kind::Call && (as<CallNode>(n).head->builtin == Builtin::Exp || as<CallNode>(n).head->builtin == Builtin::Log))
                f |= kAssume;  // exp(log z), log(exp z) need no declarations
            for (const Expr& k : kids) f |= nodes.at(k).flags;
            NodeInfo& i = nodes[n];
            i.flags = f;
            i.has_flags = true;
        }
        return nodes.at(root).flags;
    }

    const std::vector<Expr>& args(const Expr& n) {
        NodeInfo& i = nodes[n];
        if (!i.has_args) {
            i.args = args_view(n);
            i.has_args = true;
        }
        return i.args;
    }

    // This node's own proposals: the five operations, apart/collect in up to three symbols and
    // the pairwise merges of a sum.
    const std::vector<Action>& local(const Expr& node) {
        {
            NodeInfo& i = nodes[node];
            if (i.has_local) return i.local;
        }
        static const char* kOps[] = {"expand", "together", "cancel", "factor", "factor_terms"};
        std::vector<Action> out;
        Kind k = node.kind();
        if (k == Kind::Add || k == Kind::Mul || k == Kind::Pow) {
            for (const char* op : kOps) out.push_back(Action{{}, op, {}, "", Expr(), 0});
            std::vector<Expr> syms = free_symbols(node);
            if (k == Kind::Add) {
                for (size_t s = 0; s < syms.size() && s < 3; ++s) {
                    out.push_back(Action{{}, "apart", {}, "", syms[s], 0});
                    out.push_back(Action{{}, "collect", {}, "", syms[s], 0});
                }
                // Pairwise merges of terms with denominators, or sharing a symbol.
                std::vector<Expr> a = args(node);
                int pairs = 0;
                for (size_t i = 0; i < a.size() && pairs < 10; ++i)
                    for (size_t j = i + 1; j < a.size() && pairs < 10; ++j) {
                        bool fractions = has_denominator(a[i]) || has_denominator(a[j]);
                        bool shared = false;
                        for (auto& s : free_syms(a[i]))
                            if (depends_on(a[j], s)) { shared = true; break; }
                        if (!fractions && !shared) continue;
                        out.push_back(Action{{}, "merge_terms", {(int)i, (int)j}, "together", Expr(), 0});
                        if (!fractions) out.push_back(Action{{}, "merge_terms", {(int)i, (int)j}, "factor", Expr(), 0});
                        ++pairs;
                    }
            }
        }
        NodeInfo& i = nodes[node];
        i.local = std::move(out);
        i.has_local = true;
        return i.local;
    }
};

std::vector<Action> default_actions_cached(const Expr& e, long max_candidates, SearchCache& cache) {
    std::vector<Action> out;
    // Whole-expression rewrites first: assumption-guarded rules when a symbol has
    // declarations, Pythagorean rewrites when squares of trig/hyperbolic functions occur.
    {
        uint8_t f = cache.flags(e);
        if (f & kAssume) out.push_back(Action{{}, "assumptions", {}, "", Expr(), 0});
        if (f & kTrig) {
            out.push_back(Action{{}, "trig_sin", {}, "", Expr(), 0});
            out.push_back(Action{{}, "trig_cos", {}, "", Expr(), 0});
        }
        if (f & kHyper) {
            out.push_back(Action{{}, "trig_sinh", {}, "", Expr(), 0});
            out.push_back(Action{{}, "trig_cosh", {}, "", Expr(), 0});
        }
    }
    // Breadth-first over occurrences, so the root's actions come first.
    std::vector<std::pair<Expr, std::vector<int>>> frontier{{e, {}}};
    for (size_t head = 0; head < frontier.size() && (long)out.size() < max_candidates; ++head) {
        Expr node = frontier[head].first;
        std::vector<int> path = frontier[head].second;
        for (const Action& a : cache.local(node)) {
            out.push_back(a);
            out.back().path = path;
        }
        const std::vector<Expr>& a = cache.args(node);
        for (size_t i = 0; i < a.size(); ++i) {
            std::vector<int> p = path;
            p.push_back((int)i);
            frontier.push_back({a[i], std::move(p)});
        }
    }
    if ((long)out.size() > max_candidates) out.resize(max_candidates);
    return out;
}

}  // namespace

std::vector<Action> default_actions(const Expr& e, long max_candidates) {
    SearchCache cache;
    return default_actions_cached(e, max_candidates, cache);
}

namespace {

Expr op_cached(const Expr& target, const std::string& op_in, const Expr& var, SearchCache& cache);

// Memo lookup: compute(), or the remembered value/failure of an earlier identical call.
template <class F>
Expr memo(SearchCache& cache, MoveKey key, F&& compute) {
    auto it = cache.moves.find(key);
    if (it == cache.moves.end()) {
        MoveResult r;
        try {
            r.value = compute();
        } catch (const TimeBudgetExceeded&) {
            throw;
        } catch (const OperationAborted&) {
            throw;
        } catch (const std::length_error&) {
            r.length = true;
        } catch (const Error&) {
        }
        it = cache.moves.emplace(std::move(key), std::move(r)).first;
    }
    if (!it->second.value) {
        if (it->second.length) throw std::length_error("simplify: move result too large");
        throw UnsupportedDomainError("simplify: the move does not apply");
    }
    return it->second.value;
}

// Canonical forms shared between states. together(t), factor(t) and fraction(t) work on the canonical
// rational form (n, d) of t over the space of its generators G (poly.cpp: canonical_rf). When G holds
// only symbols, constants and calls other than exp (Space::simple_generators: no L0 interaction, no
// radical lift), together(t) = to_expr(n) / to_expr(d) is a faithful image of (n, d), so (together(t), G)
// determines (n, d) and with it factor(t) and fraction(t): states with equal (together, G) -- most states
// of a search, which are rewritings of one rational function -- share one factorisation and one
// fraction. Returns the key, or gens = -1 when G is not simple (no sharing).
MoveKey canonical_key(const Expr& t, SearchCache& cache) {
    MoveKey key;
    long g = cache.gens(t);
    if (!cache.gen_simple[g]) return key;
    Expr T;
    try {
        T = op_cached(t, "together", Expr(), cache);
    } catch (const TimeBudgetExceeded&) {
        throw;
    } catch (const OperationAborted&) {
        throw;
    } catch (const std::exception&) {
        return key;
    }
    key.target = T;
    key.gens = g;
    return key;
}

std::pair<Expr, Expr> fraction_cached(const Expr& t, SearchCache& cache) {
    MoveKey key = canonical_key(t, cache);
    if (key.gens < 0) key.target = t;
    auto it = cache.fractions.find(key);
    if (it == cache.fractions.end()) {
        std::pair<Expr, Expr> r;
        bool length = false;
        try {
            r = fraction(t);
        } catch (const TimeBudgetExceeded&) {
            throw;
        } catch (const OperationAborted&) {
            throw;
        } catch (const std::length_error&) {
            length = true;
        } catch (const Error&) {
        }
        it = cache.fractions.emplace(std::move(key), std::make_pair(std::move(r), length)).first;
    }
    if (!it->second.first.first) {
        if (it->second.second) throw std::length_error("simplify: move result too large");
        throw UnsupportedDomainError("simplify: the move does not apply");
    }
    return it->second.first;
}

Expr factor_shared(const Expr& t, SearchCache& cache) {
    if (t.kind() == Kind::Mul)  // factor() tries the product path first (factor_product.cpp)
        if (auto r = factor_product_fast(t)) return *r;
    MoveKey key = canonical_key(t, cache);
    if (key.gens < 0) return factor(t);
    key.op = "factor";
    return memo(cache, key, [&] { return factor(t); });
}

Expr apart_shared(const Expr& t, const Expr& v, SearchCache& cache) {
    // apart_impl(t, v, true) (tools.cpp) with its fraction and its tail shared.
    if (!v) return apply_op(t, "apart", v);
    check_same_context(t, v);
    if (v.kind() != Kind::Symbol) throw UnsupportedDomainError("apart: the variable must be a symbol");
    auto [num, den] = fraction_cached(t, cache);
    if (!depends_on(den, v)) return op_cached(t, "expand", Expr(), cache);
    MoveKey key = canonical_key(t, cache);
    if (key.gens < 0) return apart_fraction(num, den, v, true);
    key.op = "apart";
    key.var = v;
    return memo(cache, key, [&] { return apart_fraction(num, den, v, true); });
}

// Shapes on which the rational moves are known in advance (checked on 8000 random cases against the kernel
// operations; atoms are symbols, constants and calls other than exp, coefficients rational):
//   monomial  c * a1^k1 * ... (integer k): expand, together, factor and factor_terms return it unchanged;
//   linear    c0 + c1 a1 + ... (distinct atoms): factor is factor_terms (a linear polynomial is irreducible
//             up to its content).
bool plain_atom(const Expr& a) {
    Kind k = a.kind();
    return k == Kind::Symbol || k == Kind::Constant ||
           (k == Kind::Call && as<CallNode>(a).head->builtin != Builtin::Exp);
}
bool rational_num(const Num& v) { return v.is_real(); }
bool plain_power(const Expr& f) {
    if (plain_atom(f)) return true;
    if (f.kind() != Kind::Pow) return false;
    auto& p = as<PowNode>(f);
    return plain_atom(p.base) && is_integer_number(p.exp);
}
bool plain_monomial(const Expr& t) {
    if (t.kind() == Kind::Pow) return plain_power(t);
    if (t.kind() != Kind::Mul) return false;
    auto& m = as<MulNode>(t);
    if (!rational_num(m.coeff)) return false;
    for (const Expr& f : m.factors)
        if (!plain_power(f)) return false;
    return true;
}
bool plain_linear(const Expr& t) {
    if (t.kind() != Kind::Add) return false;
    auto& a = as<AddNode>(t);
    if (!rational_num(a.constant)) return false;
    for (size_t i = 0; i < a.terms.size(); ++i)
        if (!rational_num(a.coeffs[i]) || !plain_atom(a.terms[i])) return false;
    return true;
}

// apply_op memoised per (node, operation, variable); cancel is together (poly.cpp), so they share entries.
Expr op_cached(const Expr& target, const std::string& op_in, const Expr& var, SearchCache& cache) {
    const std::string& op = op_in == "cancel" ? std::string("together") : op_in;
    bool uses_var = op == "apart" || op == "collect";
    MoveKey key{target, uses_var ? var : Expr(), op, "", {}};
    auto it = cache.moves.find(key);
    if (it == cache.moves.end()) {
        MoveResult r;
        try {
            if ((op == "expand" || op == "together" || op == "factor" || op == "factor_terms") && plain_monomial(target))
                r.value = target;
            else if (op == "factor" && plain_linear(target)) r.value = op_cached(target, "factor_terms", Expr(), cache);
            else if (op == "factor") r.value = factor_shared(target, cache);
            else if (op == "apart") r.value = apart_shared(target, var, cache);
            else if (op == "collect" && var) {   // collect expands first: share the expand move's value
                check_same_context(target, var);
                r.value = collect_expanded(target, op_cached(target, "expand", Expr(), cache), {var});
            }
            else r.value = apply_op(target, op, var);
        } catch (const TimeBudgetExceeded&) {
            throw;
        } catch (const OperationAborted&) {
            throw;
        } catch (const std::length_error&) {
            r.length = true;
        } catch (const Error&) {
        }
        it = cache.moves.emplace(std::move(key), std::move(r)).first;
    }
    if (!it->second.value) {
        if (it->second.length) throw std::length_error("simplify: move result too large");
        throw UnsupportedDomainError("simplify: the move does not apply");
    }
    return it->second.value;
}

// replace_at (tools.cpp) with each rebuilt spine node memoised per (node, index, new child): the same
// subexpression results are put back into the same parents in many states.
Expr replace_at_rec_cached(const Expr& e, const std::vector<int>& path, size_t k, const Expr& value, SearchCache& cache) {
    if (k == path.size()) return value;
    const std::vector<Expr>& args = cache.args(e);
    int i = path[k];
    if (i < 0 || i >= (int)args.size()) throw UnsupportedDomainError("path index out of range");
    Expr child = replace_at_rec_cached(args[i], path, k + 1, value, cache);
    MoveKey key{e, child, "", "", {i}};
    auto it = cache.rebuilt.find(key);
    if (it != cache.rebuilt.end()) return it->second;
    std::vector<Expr> a = args;
    a[i] = child;
    Expr r = from_args(e, a);
    cache.rebuilt.emplace(std::move(key), r);
    return r;
}

Expr replace_at_cached(const Expr& e, const std::vector<int>& path, const Expr& value, SearchCache& cache) {
    check_same_context(e, value);
    return replace_at_rec_cached(e, path, 0, value, cache);
}

// apply_action with the move's value memoised per (target node, move). A move that threw is
// remembered as such and throws again (as UnsupportedDomainError or std::length_error, which the
// search treats like the original exception: the action does not apply). Wall-clock and abort
// exceptions are never memoised.
Expr apply_action_cached(const Expr& e, const Action& a, SearchCache& cache) {
    check_move(a);
    Expr target = e;
    for (int i : a.path) {
        const std::vector<Expr>& args = cache.args(target);
        if (i < 0 || i >= (int)args.size()) throw UnsupportedDomainError("path index out of range");
        target = args[i];
    }
    Expr value;
    if (a.op == "merge_terms") {
        // merge_terms (tools.cpp) with its inner operation memoised on the merged sum, which
        // recurs across states even when the enclosing sum is new.
        if (target.kind() != Kind::Add) throw UnsupportedDomainError("merge_terms: the target must be a sum");
        const std::vector<Expr>& args = cache.args(target);
        std::vector<bool> chosen(args.size(), false);
        for (int i : a.indices) {
            if (i < 0 || i >= (int)args.size()) throw UnsupportedDomainError("merge_terms: index out of range");
            if (chosen[i]) throw UnsupportedDomainError("merge_terms: repeated index");
            chosen[i] = true;
        }
        if (a.indices.size() < 2) throw UnsupportedDomainError("merge_terms: choose at least two terms");
        std::vector<Expr> picked, rest;
        for (size_t i = 0; i < args.size(); ++i) (chosen[i] ? picked : rest).push_back(args[i]);
        rest.push_back(op_cached(add(e.ctx(), picked), a.inner_op.empty() ? "together" : a.inner_op, a.var, cache));
        value = add(e.ctx(), rest);
    } else {
        value = op_cached(target, a.op, a.var, cache);
    }
    return replace_at_cached(e, a.path, value, cache);
}

double measure_cached(const Expr& e, const std::string& name, SearchCache& cache) {
    if (name == "leaf_count") return (double)leaf_count_cached(e, cache.leaves);
    return measure(e, name);
}

// Value of a rational expression over the generators at a point (gens -> numbers); nullopt when a
// denominator vanishes there.
std::optional<Num> value_at(const Expr& e, const ExprMap<Num>& point) {
    switch (e.kind()) {
        case Kind::Number: return num_of(e);
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            Num v = a.constant;
            for (size_t i = 0; i < a.terms.size(); ++i) {
                auto t = value_at(a.terms[i], point);
                if (!t) return std::nullopt;
                v += a.coeffs[i] * *t;
            }
            return v;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            Num v = m.coeff;
            for (auto& f : m.factors) {
                auto t = value_at(f, point);
                if (!t) return std::nullopt;
                v *= *t;
            }
            return v;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            if (!is_integer_number(p.exp) || !num_of(p.exp).fits_si()) return std::nullopt;
            auto b = value_at(p.base, point);
            long k = num_of(p.exp).get_si();
            if (!b || (k < 0 && b->is_zero())) return std::nullopt;
            return b->pow_si(k);
        }
        default: {
            auto it = point.find(e);
            if (it == point.end()) return std::nullopt;
            return it->second;
        }
    }
}

Builtin trig_partner(Builtin b) {
    switch (b) {
        case Builtin::Sin: return Builtin::Cos;
        case Builtin::Cos: return Builtin::Sin;
        case Builtin::Sinh: return Builtin::Cosh;
        case Builtin::Cosh: return Builtin::Sinh;
        default: return Builtin::None;
    }
}

bool is_call_of(const Expr& e, Builtin b) {
    return e.kind() == Kind::Call && as<CallNode>(e).head->builtin == b && !as<CallNode>(e).head->is_derivative();
}

// A lower bound for the leaf count of every state the default search can reach from e, or 1 (every
// expression has a leaf). The search stops when its best state reaches the bound: a later state replaces
// the best only when strictly cheaper, so the answer is unchanged.
//
// The bound beyond 1 is for rational expressions in inert atoms (symbols, constants and calls other than
// exp whose arguments contain no sum, product or power; G below). Then every move is a formal identity of
// rational functions over the atoms, except the Pythagorean rewrites, which may exchange sin(u) and cos(u)
// (sinh(u) and cosh(u)) -- so G may hold at most one atom of each such pair -- and the assumption rules,
// which leave such expressions alone when they leave every atom alone (checked). No move acts inside an atom
// (moves are proposed at sums, products and powers). So every reachable state equals the canonical form
// R = together(e) in the function field K of the atoms, the partners and the Pythagorean relations. In K,
// R depends on each atom g of its canonical form (for a sin/cos pair: on the pair; R has only one of them
// and sin(u) is transcendental over the rest), so each state holds an occurrence of g or its partner (same
// leaf count) outside the atoms; these occurrences are disjoint. A state without number leaves outside the
// atoms is a sum of products of atoms (a power needs a number exponent), which is >= 0 at any point where
// the atoms are >= 0 and the relations hold, e.g. P: every atom 0 except cos and cosh 1, and which vanishes
// at P when there is no sin/cos/sinh/cosh atom (P is then the origin); so if R(P) is negative or non-real
// (or nonzero at the origin) a number leaf is needed. A state that is not a single atom has a head with at
// least two operands, each holding a leaf: with one atom g that is lc(g) + 2.
double measure_floor(const Expr& e, const std::string& name, SearchCache* cache) {
    if (name != "leaf_count") return -1;  // no bound used
    if (!cache) return 1;
    long g = cache->gens(e);
    if (!cache->gen_simple[g]) return 1;
    const std::vector<const Node*>& G = cache->gen_sets[g];
    ExprMap<Num> point;
    bool trig = false;   // a sin/cos/sinh/cosh atom: P is not the origin
    for (const Node* n : G) {
        Expr x(n);
        for (const Expr& d : postorder(x))
            if (d.kind() == Kind::Add || d.kind() == Kind::Mul || d.kind() == Kind::Pow) return 1;   // not inert
        try {
            if (apply_assumptions(x) != x) return 1;
        } catch (const TimeBudgetExceeded&) {
            throw;
        } catch (const std::exception&) {
            return 1;
        }
        Num v(0);
        if (x.kind() == Kind::Call) {
            Builtin b = as<CallNode>(x).head->builtin;
            Builtin partner = as<CallNode>(x).head->is_derivative() ? Builtin::None : trig_partner(b);
            if (partner != Builtin::None) {
                for (const Node* m : G) {
                    Expr y(m);
                    if (is_call_of(y, partner) && as<CallNode>(y).args == as<CallNode>(x).args) return 1;   // both of a pair
                }
                if (b == Builtin::Cos || b == Builtin::Cosh) v = Num(1);
                trig = true;
            }
        }
        point.emplace(x, v);
    }
    Expr T;
    try {
        T = op_cached(e, "together", Expr(), *cache);
    } catch (const TimeBudgetExceeded&) {
        throw;
    } catch (const std::exception&) {
        return 1;
    }
    if (T.kind() == Kind::Number) return std::min<double>((double)leaf_count_cached(T, cache->leaves), 3);
    const std::vector<const Node*>& dep = cache->gen_sets[cache->gens(T)];
    double bound = 0;
    for (const Node* n : dep) bound += (double)leaf_count_cached(Expr(n), cache->leaves);
    bool number = false;
    if (auto r = value_at(T, point)) number = !r->is_real() || r->is_negative_real() || (!trig && !r->is_zero());
    // A state that is not a single atom has a head over at least two operands, each with a leaf.
    bool head = dep.size() >= 2 || T.get() != dep[0];
    return bound + (head ? 1 : 0) + (number || (head && dep.size() == 1) ? 1 : 0);
}

// Reference mode for A/B verification of the caches (WOLFSYMB_SIMPLIFY_REFERENCE=1): the uncached search.
bool reference_mode() {
    const char* v = std::getenv("WOLFSYMB_SIMPLIFY_REFERENCE");
    return v && *v && *v != '0';
}

}  // namespace

namespace {

struct State {
    Expr expr;
    double cost;
    long parent;     // index into the state table, -1 for the root
    Action action;   // the action that produced this state
    long depth=0;
    // Canonical form inherited from the parent (see formal_move): together(parent) and gens(parent).
    Expr together;
    long gens = -1;
};

// Moves that rewrite their target into a formally equal rational expression over the same atoms.
bool formal_op(const std::string& op) {
    return op == "expand" || op == "together" || op == "cancel" || op == "factor" || op == "factor_terms" ||
           op == "apart" || op == "collect";
}

// True when the action is a formal rational identity of e as a whole: a formal operation at a sum,
// product or integer power reached from the root through sums, products and integer powers only
// (never inside a function argument or a radical, whose atoms it would change).
bool formal_move(const Expr& e, const Action& a, SearchCache& cache) {
    if (!(a.op == "merge_terms" ? (a.inner_op.empty() || formal_op(a.inner_op)) : formal_op(a.op))) return false;
    auto rational_node = [](const Expr& n) {
        return n.kind() == Kind::Add || n.kind() == Kind::Mul || (n.kind() == Kind::Pow && is_integer_number(as<PowNode>(n).exp));
    };
    Expr n = e;
    for (int i : a.path) {
        if (!rational_node(n)) return false;
        const std::vector<Expr>& args = cache.args(n);
        if (i < 0 || i >= (int)args.size()) return false;
        n = args[i];
    }
    return rational_node(n);
}

// ---------------------------------------------------------------- equality-saturation stage
//
// The moves of the search as analysis-backed rewrites on an e-graph (cpp/rewrite/egraph.hpp): every e-node that is
// a sum, product or power gets the search's local moves once (expand, factor_terms, collect in up to three symbols,
// the pairwise merges of a sum; trig/hyperbolic Pythagorean rewrites at sums with such squares and at the root;
// assumption rules at the root), and every rational canonical form gets together, factor and apart once (when the
// generators are simple these depend only on the canonical form: canonical_key). Each result is added and merged
// into the node's class. Rounds run until no new e-node appears (saturated) or a limit is hit; the cheapest member
// of the root class is then extracted. Where the search revisits whole-expression states that differ in one
// subterm, the e-graph applies each move once per subterm and lets extraction combine the choices.
struct EgraphRun {
    Expr best;
    double cost = 0;
    bool saturated = false;
    long nodes = 0, classes = 0, rounds = 0;
};

EgraphRun egraph_run(const Expr& e, const SimplifyOptions& o, SearchCache& cache) {
    eg::EGraph g;
    const eg::Id root = g.add(e);
    const double floor = measure_floor(e, "leaf_count", &cache);
    std::vector<char> done;
    std::unordered_set<MoveKey, MoveKeyHash> canon_done;
    ExprSet seen_best;   // root representatives already given the whole-expression moves
    static const std::string kExpand = "expand", kTogether = "together", kFactor = "factor", kTerms = "factor_terms",
                             kApart = "apart", kCollect = "collect";
    EgraphRun run;
    auto lc = [&](const Expr& v) { return (double)leaf_count_cached(v, cache.leaves); };
    Expr optimal;   // a member of the root class that reaches the lower bound: the search can stop
    // The moves of one operand x in class c. `whole`: x represents the root class (whole-expression moves).
    auto process = [&](const Expr& x, eg::Id c, bool whole) {
        const Kind k = x.kind();
        if (optimal || !(k == Kind::Add || k == Kind::Mul || k == Kind::Pow)) return;
        check_deadline();
        auto put = [&](const Expr& v) {
            if (!v || v == x) return;
            g.merge(c, g.add(v));
            if (!optimal && g.find(c) == g.find(root) && lc(v) <= floor) optimal = v;
        };
        auto op = [&](const std::string& name, const Expr& var) {
            if (optimal) return;
            try {
                put(op_cached(x, name, var, cache));
            } catch (const TimeBudgetExceeded&) {
                throw;
            } catch (const OperationAborted&) {
                throw;
            } catch (const std::exception&) {
            }
        };
        const std::vector<Expr>& syms = cache.free_syms(x);
        // Canonical moves: once per canonical form (per operand when the generators are not simple).
        MoveKey ck = canonical_key(x, cache);
        if (ck.gens < 0 || canon_done.insert(ck).second) {
            op(kTogether, Expr());
            op(kFactor, Expr());
            for (size_t s = 0; s < syms.size() && s < 3; ++s) op(kApart, syms[s]);
        } else {
            put(ck.target);   // the canonical form joins this class with the one that had the moves
        }
        op(kExpand, Expr());
        op(kTerms, Expr());
        if (k == Kind::Add) {
            for (size_t s = 0; s < syms.size() && s < 3; ++s) op(kCollect, syms[s]);
            // Pairwise merges of terms with denominators, or sharing a symbol (as the search proposes them).
            const std::vector<Expr>& a = cache.args(x);
            int pairs = 0;
            for (size_t p = 0; p < a.size() && pairs < 10; ++p)
                for (size_t q = p + 1; q < a.size() && pairs < 10; ++q) {
                    bool fractions = cache.has_denominator(a[p]) || cache.has_denominator(a[q]);
                    bool shared = false;
                    for (auto& s : cache.free_syms(a[p]))
                        if (depends_on(a[q], s)) { shared = true; break; }
                    if (!fractions && !shared) continue;
                    ++pairs;
                    for (const std::string* inner : {&kTogether, &kFactor}) {
                        if (inner == &kFactor && fractions) continue;
                        try {
                            Expr merged = op_cached(add(x.ctx(), {a[p], a[q]}), *inner, Expr(), cache);
                            std::vector<Expr> rest;
                            for (size_t r = 0; r < a.size(); ++r)
                                if (r != p && r != q) rest.push_back(a[r]);
                            rest.push_back(merged);
                            put(add(x.ctx(), rest));
                        } catch (const TimeBudgetExceeded&) {
                            throw;
                        } catch (const OperationAborted&) {
                            throw;
                        } catch (const std::exception&) {
                        }
                    }
                }
        }
        const uint8_t f = cache.flags(x);
        if ((f & kTrig) && (k == Kind::Add || whole)) {
            op("trig_sin", Expr());
            op("trig_cos", Expr());
        }
        if ((f & kHyper) && (k == Kind::Add || whole)) {
            op("trig_sinh", Expr());
            op("trig_cosh", Expr());
        }
        if ((f & kAssume) && whole) op("assumptions", Expr());
    };
    std::vector<eg::Extracted> best;
    auto extract = [&] {
        best = g.extract(lc);
        return best[g.find(root)];
    };
    ExprSet processed;
    for (long round = 0; round < o.egraph_iterations; ++round) {
        const size_t n = g.num_nodes();
        run.rounds = round + 1;
        if (o.egraph_all_nodes) {
            // Textbook saturation: every e-node's own expression is an operand.
            done.resize(n, 0);
            for (size_t i = 0; i < n; ++i) {
                if (done[i] || !g.node(i).alive) continue;
                done[i] = 1;
                const Expr x = g.node(i).expr;
                process(x, g.class_of(i), g.class_of(i) == g.find(root));
            }
        } else {
            // Operands: the cheapest member of every class (extraction so far), and every e-node of the root class
            // (each whole-expression form, as each state is one in the search: chains of moves through forms that
            // are not the cheapest -- together, then a Pythagorean rewrite, then together again -- need them).
            extract();
            std::vector<std::pair<Expr, eg::Id>> todo;
            for (size_t c = 0; c < best.size(); ++c)
                if (best[c].expr && g.find((eg::Id)c) == (eg::Id)c && processed.insert(best[c].expr).second)
                    todo.push_back({best[c].expr, (eg::Id)c});
            for (size_t i = 0; i < n; ++i)
                if (g.node(i).alive && g.class_of(i) == g.find(root) && processed.insert(g.node(i).expr).second)
                    todo.push_back({g.node(i).expr, g.find(root)});
            // The root first, then the other classes from the latest (top-down), as the search's breadth-first order.
            std::stable_sort(todo.begin(), todo.end(), [&](const auto& p, const auto& q) {
                bool rp = g.find(p.second) == g.find(root), rq = g.find(q.second) == g.find(root);
                if (rp != rq) return rp;
                return p.second > q.second;
            });
            for (auto& [x, c] : todo) process(x, c, g.find(c) == g.find(root));
        }
        // The root's cheapest member so far gets the moves as a whole expression: it combines choices made in
        // different classes, which no single e-node's own expression shows (sqrt((x + 3)^2) under x > 0, trig
        // squares in one sum).
        g.rebuild();
        if (optimal) break;
        eg::Extracted r = extract();
        if (r.expr && r.cost <= floor) break;   // no expression is cheaper than the bound: optimal
        if (r.expr && seen_best.insert(r.expr).second) {
            process(r.expr, g.find(root), true);
            g.rebuild();
        }
        bool fresh = false;
        for (size_t i = n; i < g.num_nodes() && !fresh; ++i) fresh = g.node(i).alive;
        if (!fresh) {
            run.saturated = true;
            break;
        }
        if ((long)g.num_alive() > o.egraph_nodes) break;
    }
    eg::Extracted r = optimal ? eg::Extracted{optimal, lc(optimal), 0} : extract();
    if (r.expr && r.cost <= floor) run.saturated = true;   // proved optimal
    run.best = r.expr ? r.expr : e;
    run.cost = r.expr ? r.cost : lc(e);
    run.nodes = (long)g.num_alive();
    run.classes = (long)g.num_classes();
    return run;
}

struct QueueItem {
    double key;      // cost + estimate
    double prior;
    long order;      // insertion order: deterministic tie-break
    long state;
    std::string tie;
    bool operator<(const QueueItem& o) const {  // priority_queue is a max-heap
        if (key != o.key) return key > o.key;
        if (tie != o.tie) return tie > o.tie;
        if (prior != o.prior) return prior < o.prior;
        return order > o.order;
    }
};

}  // namespace

SimplifyResult simplify(const Expr& e, const SimplifyStrategy& strategy, const SimplifyOptions& options) {
    ScopedDeadline scope(options.seconds);
    const bool cached = !reference_mode();
    SearchCache cache;
    std::vector<State> states;
    ExprMap<long> seen;
    bool pruned=false, exhausted=false;
    std::priority_queue<QueueItem> frontier;
    long order = 0;
    auto key_of = [&](const Expr& x, double cost) {
        return cost + (strategy.estimate ? strategy.estimate(x) : 0.0);
    };
    double c0 = cached ? measure_cached(e, options.measure, cache) : measure(e, options.measure);
    size_t e_nodes = options.growth_factor > 0 ? stats(e).unique_nodes : 0;
    const double floor = measure_floor(e, options.measure,
                                       cached && !strategy.propose && !strategy.apply && strategy.default_on_empty ? &cache : nullptr);
    states.push_back(State{e, c0, -1, Action{}});
    seen[e]=0;
    auto tie_of=[&](const Expr& value){return strategy.tie_key?strategy.tie_key(value):std::string();};
    frontier.push(QueueItem{key_of(e, c0), 0, order++, 0,tie_of(e)});
    long best = 0, goal_best=(!strategy.accept || strategy.accept(e))?0:-1, best_at = 0;  // best state and the expansion count when it was found
    SimplifyResult res;
    if(strategy.apply)res.trust="executor_asserted";
    res.cost_before = c0;
    res.status = "complete";
    // Equality-saturation stage (default strategy and leaf count only).
    const bool use_egraph = cached && options.egraph > 0 && options.measure == "leaf_count" && !strategy.propose &&
                            !strategy.estimate && !strategy.apply && !strategy.accept && !strategy.tie_key &&
                            strategy.default_on_empty;
    EgraphRun egr;
    if (use_egraph) {
        try {
            egr = egraph_run(e, options, cache);
        } catch (const TimeBudgetExceeded&) {
            egr = EgraphRun{};
        }
        res.egraph_nodes = egr.nodes;
        res.egraph_classes = egr.classes;
        res.egraph_rounds = egr.rounds;
        if (options.egraph == 1 && egr.saturated) {
            res.status = "saturated";
            res.value = egr.cost < c0 ? egr.best : e;
            res.cost_after = std::min(egr.cost, c0);
            res.best_checked = res.value;
            if (res.value != e) res.trace.push_back(Step{Action{{}, "egraph", {}, "", Expr(), 0}, res.value, res.cost_after});
            return res;
        }
    }
    try {
        if(options.zero_seconds_is_limit && options.seconds<=0)res.status="time";
        while (!frontier.empty() && !(options.zero_seconds_is_limit && options.seconds<=0)) {
            if(seen.at(states[frontier.top().state].expr)<states[frontier.top().state].depth){frontier.pop();continue;}
            if(options.max_depth>=0 && states[frontier.top().state].depth>=options.max_depth){pruned=true;frontier.pop();continue;}
            if (res.states >= options.max_states) {
                res.status = "budget";
                break;
            }
            if (options.patience > 0 && res.states - best_at >= options.patience) {
                res.status = "stalled";
                break;
            }
            if (options.patience < 0) {
                // "auto" patience, encoded as -(10000 m + 1000 f + 10 k) (f, k < 10): a plateau is
                // max(m, f * c0, k * best_at) expansions without improvement (m = 8 when 0; c0 the measure of the
                // input, best_at the expansion that found the best form): a larger input or a best form found late
                // gets a longer search
                const long code = -options.patience, m = code / 10000 ? code / 10000 : 8;
                const double f = (double)((code / 100) % 100) / 10.0, k = (double)(code % 100) / 10.0;
                const long plateau = std::max<long>(std::max<long>(m, (long)std::ceil(f * c0)),
                                                    (long)std::ceil(k * (double)best_at));
                if (res.states - best_at >= plateau) {
                    res.status = "plateau";
                    break;
                }
            }
            if (cached && !strategy.accept && res.states > 0 && states[best].cost <= floor) {
                // Sound early exit: no expression measures less than `floor`, and a later state replaces
                // the best only when strictly cheaper, so the rest of the search cannot change the answer.
                res.status = "optimal";
                break;
            }
            check_deadline();
            QueueItem item = frontier.top();
            frontier.pop();
            ++res.states;res.max_depth_expanded=std::max(res.max_depth_expanded,states[item.state].depth);
            Expr cur = states[item.state].expr;
            if (cached && states[item.state].together && cache.gens(cur) == states[item.state].gens) {
                // A formal rewrite of its parent over the same simple atoms: same rational function,
                // same generators, so together(cur) is the parent's canonical form (poly.cpp: the form
                // is unique) -- seeded instead of recomputed.
                cache.moves.emplace(MoveKey{cur, Expr(), "together", "", {}}, MoveResult{states[item.state].together, false});
            }
            Expr cur_together;   // together(cur) when known, for the children
            long cur_gens = -1;
            if (cached && !strategy.apply) {
                cur_gens = cache.gens(cur);
                if (cache.gen_simple[cur_gens]) {
                    auto it = cache.moves.find(MoveKey{cur, Expr(), "together", "", {}});
                    if (it != cache.moves.end()) cur_together = it->second.value;
                }
            }
            std::vector<Action> actions;
            if (strategy.propose) actions = strategy.propose(cur);
            if (actions.empty() && strategy.default_on_empty)
                actions = cached ? default_actions_cached(cur, options.max_candidates, cache) : default_actions(cur, options.max_candidates);
            for (const Action& a : actions) {
                check_deadline();
                if(options.max_actions>=0 && res.actions_attempted>=options.max_actions){res.status="budget";break;}
                ++res.actions_attempted;
                Expr next;
                try {
                    next = strategy.apply ? strategy.apply(cur, a) : cached ? apply_action_cached(cur, a, cache) : apply_action(cur, a);
                } catch (const TimeBudgetExceeded&) {
                    throw;
                } catch (const std::length_error&) {
                    pruned=true;continue;
                } catch (const Error&) {
                    pruned=true;continue;  // the action does not apply here
                }
                long depth=states[item.state].depth+1;
                auto previous=seen.find(next);if(previous!=seen.end() && (options.max_depth<0 || previous->second<=depth))continue;
                if(options.growth_factor>0 && stats(next).unique_nodes>e_nodes*options.growth_factor){pruned=true;continue;}
                seen[next]=depth;
                double cost = cached ? measure_cached(next, options.measure, cache) : measure(next, options.measure);
                long idx = (long)states.size();
                states.push_back(State{next, cost, item.state, a,depth});
                if (!cur_together) {   // the together move of this state may have been evaluated by now
                    if (cur_gens >= 0 && cache.gen_simple[cur_gens]) {
                        auto it = cache.moves.find(MoveKey{cur, Expr(), "together", "", {}});
                        if (it != cache.moves.end()) cur_together = it->second.value;
                    }
                }
                if (cur_together && formal_move(cur, a, cache)) {
                    states.back().together = cur_together;
                    states.back().gens = cur_gens;
                }
                res.max_depth_reached=std::max(res.max_depth_reached,depth);
                frontier.push(QueueItem{key_of(next, cost), a.prior, order++, idx,tie_of(next)});
                if((!strategy.accept || strategy.accept(next)) && (goal_best<0 || cost<states[goal_best].cost))goal_best=idx;
                if (cost < states[best].cost) {  // first found wins ties: deterministic
                    best = idx;
                    best_at = res.states;
                    if (cached && !strategy.accept && cost <= floor) {
                        // The "optimal" exit below, taken without computing the rest of this state's moves: no
                        // later state can be strictly cheaper than the bound, so the answer is the same.
                        res.status = "optimal";
                        break;
                    }
                }
            }
            if(res.status=="budget" || res.status=="optimal")break;
        }
        exhausted=frontier.empty();
    } catch (const TimeBudgetExceeded&) {
        res.status = "time";  // a wall-clock abort: unlike "budget", the result may depend on the machine
    }
    res.best_checked=states[best].expr;
    res.goal_satisfied=goal_best>=0;
    if(goal_best>=0)best=goal_best;
    res.search_complete=exhausted && res.status=="complete" && !pruned && (!strategy.enumeration_complete || strategy.enumeration_complete());
    res.value = states[best].expr;
    res.cost_after = states[best].cost;
    std::vector<Step> rev;
    for (long s = best; states[s].parent >= 0; s = states[s].parent)
        rev.push_back(Step{states[s].action, states[s].expr, states[s].cost});
    res.trace.assign(rev.rbegin(), rev.rend());
    if (use_egraph && egr.best && egr.cost < res.cost_after) {   // the e-graph found a strictly cheaper form
        res.value = res.best_checked = egr.best;
        res.cost_after = egr.cost;
        res.trace.assign(1, Step{Action{{}, "egraph", {}, "", Expr(), 0}, egr.best, egr.cost});
    }
    return res;
}

}  // namespace wolfsymb
