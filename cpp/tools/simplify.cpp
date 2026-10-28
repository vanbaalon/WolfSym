#include "tools/simplify.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <deque>
#include <iterator>
#include <map>
#include <memory>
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
//
// Bookkeeping (W9-2): moves are small integer codes, the tables are open-addressing arrays keyed by node
// pointers (each entry holds a reference to its node, so a key cannot be reused while the cache lives), per-node
// data sits in a deque (stable references) indexed by node, and a move that does not apply is a status, not an
// exception, on the hot path.

// The moves, as codes (cancel is together: poly.cpp).
enum Op : uint8_t { kNoOp, kExpand, kTogether, kFactor, kFactorTerms, kApart, kCollect, kMergeTerms, kAssumptions,
                    kTrigSin, kTrigCos, kTrigSinh, kTrigCosh, kCancel, kNumOps };
const char* const kOpNames[kNumOps] = {"", "expand", "together", "factor", "factor_terms", "apart", "collect",
                                       "merge_terms", "assumptions", "trig_sin", "trig_cos", "trig_sinh",
                                       "trig_cosh", "cancel"};

Op op_code(const std::string& s) {
    for (int i = 1; i < kNumOps; ++i)
        if (s == kOpNames[i]) return (Op)i;
    return kNoOp;
}

inline size_t mix_ptr(const void* p) {
    uint64_t x = (uint64_t)(uintptr_t)p;
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    return (size_t)x;
}
inline size_t mix2(size_t h, size_t v) { return h ^ (v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2)); }

// Open addressing with linear probing; pointers to values are valid until the next insertion.
template <class K, class V, class H>
class FlatMap {
public:
    V* find(const K& k) {
        if (slots_.empty()) return nullptr;
        for (size_t i = H()(k) & mask_;; i = (i + 1) & mask_) {
            Slot& s = slots_[i];
            if (!s.used) return nullptr;
            if (s.key == k) return &s.val;
        }
    }
    // The value of k, inserted as `v` when absent; second: inserted.
    std::pair<V*, bool> emplace(const K& k, V v) {
        if ((n_ + 1) * 2 > slots_.size()) grow();
        for (size_t i = H()(k) & mask_;; i = (i + 1) & mask_) {
            Slot& s = slots_[i];
            if (!s.used) {
                s.used = true;
                s.key = k;
                s.val = std::move(v);
                ++n_;
                return {&s.val, true};
            }
            if (s.key == k) return {&s.val, false};
        }
    }
    bool insert(const K& k) { return emplace(k, V()).second; }

private:
    struct Slot {
        bool used = false;
        K key;
        V val;
    };
    void grow() {
        std::vector<Slot> old = std::move(slots_);
        slots_.clear();
        slots_.resize(old.empty() ? 64 : old.size() * 2);
        mask_ = slots_.size() - 1;
        for (Slot& s : old) {
            if (!s.used) continue;
            size_t i = H()(s.key) & mask_;
            while (slots_[i].used) i = (i + 1) & mask_;
            slots_[i] = std::move(s);
        }
    }
    std::vector<Slot> slots_;
    size_t mask_ = 0, n_ = 0;
};

struct MoveKey {
    Expr target, var;
    uint8_t op = kNoOp;
    long gens = -1;
    bool operator==(const MoveKey& o) const {
        return target == o.target && var == o.var && op == o.op && gens == o.gens;
    }
};
struct MoveKeyHash {
    size_t operator()(const MoveKey& k) const {
        size_t h = mix_ptr(k.target.get());
        h = mix2(h, mix_ptr(k.var.get()));
        h = mix2(h, (size_t)k.op);
        return mix2(h, (size_t)k.gens);
    }
};
// (node, argument index, new argument) -> the node rebuilt (replace_at_rec_cached).
struct RebuildKey {
    Expr node, child;
    int index = 0;
    bool operator==(const RebuildKey& o) const { return node == o.node && child == o.child && index == o.index; }
};
struct RebuildKeyHash {
    size_t operator()(const RebuildKey& k) const {
        return mix2(mix2(mix_ptr(k.node.get()), mix_ptr(k.child.get())), (size_t)k.index);
    }
};

struct MoveResult {
    Expr value;       // empty: the move does not apply (it threw)
    bool length = false;
    bool same = false;   // apply_*_try only: the move leaves its target (so the state) as it is
};

constexpr uint8_t kAssume = 1, kTrig = 2, kHyper = 4;

// A default proposal without the weight of an Action (five strings, two vectors, three expressions): the move,
// the merged pair of a merge_terms (i < j; the inner move), the variable of apart/collect (a symbol that its
// node's free-symbol list keeps alive). The path of the occurrence is kept apart.
struct DAct {
    Op op = kNoOp, inner = kNoOp;
    int i = -1, j = -1;
    const Node* var = nullptr;
    // Set (on a node's own proposal, see SearchCache::local) once the move is known to leave its node as it is: the
    // value of a move is a function of the node, so every later state holding that node skips the proposal.
    mutable bool noop = false;
};

// The Action a DAct stands for, as local() used to build it.
Action to_action(const DAct& d, const int* path, size_t len) {
    Action a;
    a.path.assign(path, path + len);
    a.op = kOpNames[d.op];
    if (d.op == kMergeTerms) a.indices = {d.i, d.j};
    a.inner_op = kOpNames[d.inner];
    if (d.var) a.var = Expr(d.var);
    return a;
}

struct NodeInfo {
    Expr node;                      // keeps the key alive
    uint8_t flags = 0;              // kAssume | kTrig | kHyper anywhere in the subtree
    bool has_flags = false, has_args = false, has_local = false, has_gens = false, has_syms = false;
    bool has_fractional = false, fractional = false;
    bool binder = false;            // a rootSum (bound symbol) in the subtree
    long gens = -1;                 // interned generator set (collect_gens, rational mode)
    std::vector<DAct> local;        // this node's own proposals (empty path)
    std::vector<Expr> args;         // args_view(node)
    std::vector<Expr> free;         // free_symbols(node), canonical order
    std::vector<const Node*> all;   // every symbol node in the subtree (bound ones too), when binder
};

struct PtrHash {
    size_t operator()(const Node* p) const { return mix_ptr(p); }
};

template <class F>
inline void for_children(const Expr& n, F&& f) {
    switch (n.kind()) {
        case Kind::Call:
            for (const Expr& a : as<CallNode>(n).args) f(a);
            break;
        case Kind::Pow:
            f(as<PowNode>(n).base);
            f(as<PowNode>(n).exp);
            break;
        case Kind::Mul:
            for (const Expr& a : as<MulNode>(n).factors) f(a);
            break;
        case Kind::Add:
            for (const Expr& a : as<AddNode>(n).terms) f(a);
            break;
        default: break;
    }
}

bool binds_symbol(const Expr& n) {   // rootSum(p, form, t) binds t (expr/ops.cpp)
    return n.kind() == Kind::Call && as<CallNode>(n).head->builtin == Builtin::RootSum &&
           !as<CallNode>(n).head->is_derivative();
}

struct SearchCache {
    FlatMap<const Node*, uint32_t, PtrHash> index;
    std::deque<NodeInfo> infos;
    FlatMap<MoveKey, MoveResult, MoveKeyHash> moves;
    FlatMap<MoveKey, std::pair<std::pair<Expr, Expr>, bool>, MoveKeyHash> fractions;
    FlatMap<RebuildKey, Expr, RebuildKeyHash> rebuilt;
    ExprMap<long> leaves;
    unsigned deadline_ticks = 0;   // op_try polls the clock every 4th computed move (the kernel polls inside)

    // Size bounds (W10-18, SizeLimits): the leaf count of the input, the work done by the computed moves (leaves of
    // target and result) and the leaves of the results kept.
    long root_leaves = 0;
    double work = 0, stored = 0;
    ExprMap<std::pair<double, double>> terms;   // expand_terms memo: (terms, peak over the subterms)

    // Generator sets, interned: gens(t) is the set collect_gens(t, Mode::Rational) builds in poly.cpp
    // (symbols, constants, calls, and powers with a non-integer exponent or a numeric base).
    std::map<std::vector<const Node*>, long> gen_ids;
    std::vector<bool> gen_simple;   // only symbols, constants and calls other than exp
    std::vector<std::vector<const Node*>> gen_sets;

    NodeInfo& info(const Expr& n) {
        auto [slot, fresh] = index.emplace(n.get(), (uint32_t)infos.size());
        if (fresh) {
            infos.emplace_back();
            infos.back().node = n;
        }
        return infos[*slot];
    }
    NodeInfo* known(const Expr& n) {
        uint32_t* slot = index.find(n.get());
        return slot ? &infos[*slot] : nullptr;
    }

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

    // The generator children of a node (collect_gens): the operands of sums and products, the base of an
    // integer power of a non-number; none for an atom.
    template <class F>
    static void gen_kids(const Expr& n, F&& f) {
        switch (n.kind()) {
            case Kind::Add:
                for (const Expr& t : as<AddNode>(n).terms) f(t);
                break;
            case Kind::Mul:
                for (const Expr& t : as<MulNode>(n).factors) f(t);
                break;
            case Kind::Pow: {
                auto& p = as<PowNode>(n);
                if (is_integer_number(p.exp) && !is_number(p.base)) f(p.base);
                break;
            }
            default: break;
        }
    }

    long gens(const Expr& root) {
        if (NodeInfo* i = known(root); i && i->has_gens) return i->gens;
        auto done = [&](const Expr& n) { NodeInfo* i = known(n); return i && i->has_gens; };
        std::vector<std::pair<Expr, bool>> stack{{root, false}};
        while (!stack.empty()) {
            auto [n, expanded] = stack.back();
            stack.pop_back();
            if (done(n)) continue;
            if (!expanded) {
                stack.push_back({n, true});
                gen_kids(n, [&](const Expr& k) {
                    if (!done(k)) stack.push_back({k, false});
                });
                continue;
            }
            std::vector<const Node*> g;
            Kind k = n.kind();
            bool kids = false;
            gen_kids(n, [&](const Expr&) { kids = true; });
            bool atom = k == Kind::Pow ? !kids : !(k == Kind::Number || k == Kind::Add || k == Kind::Mul);
            if (atom) {
                g.push_back(n.get());
            } else {
                gen_kids(n, [&](const Expr& c) {
                    const auto& cg = gen_sets[known(c)->gens];
                    std::vector<const Node*> u;
                    std::set_union(g.begin(), g.end(), cg.begin(), cg.end(), std::back_inserter(u));
                    g.swap(u);
                });
            }
            long id = intern(std::move(g));
            NodeInfo& i = info(n);
            i.gens = id;
            i.has_gens = true;
        }
        return known(root)->gens;
    }

    bool has_denominator(const Expr& t);   // below fraction_cached

    // A polynomial in its atoms with integer coefficients (no negative power, no fraction or non-real number
    // outside the atoms): its fraction (poly.cpp: canonical form, content moved out) has denominator 1.
    static bool integral_polynomial(const Expr& t) {
        auto integral = [](const Num& v) { return v.is_integer(); };
        std::vector<const Node*> stack{t.get()};
        while (!stack.empty()) {
            const Node* p = stack.back();
            stack.pop_back();
            switch (p->kind) {
                case Kind::Number:
                    if (!integral(static_cast<const NumberNode*>(p)->value)) return false;
                    break;
                case Kind::Add: {
                    auto& a = *static_cast<const AddNode*>(p);
                    if (!integral(a.constant)) return false;
                    for (auto& c : a.coeffs)
                        if (!integral(c)) return false;
                    for (auto& x : a.terms) stack.push_back(x.get());
                    break;
                }
                case Kind::Mul: {
                    auto& m = *static_cast<const MulNode*>(p);
                    if (!integral(m.coeff)) return false;
                    for (auto& x : m.factors) stack.push_back(x.get());
                    break;
                }
                case Kind::Pow: {
                    auto& pw = *static_cast<const PowNode*>(p);
                    if (!is_integer_number(pw.exp) || is_number(pw.base)) break;   // an atom (collect_gens)
                    if (num_of(pw.exp).is_negative_real()) return false;
                    stack.push_back(pw.base.get());
                    break;
                }
                default: break;   // symbols, constants, calls: atoms
            }
        }
        return true;
    }

    // free_symbols(t) (canonical order) from the children's sets: computed once per node of the search, not by
    // a traversal of every new node. Subtrees with a rootSum (which binds its last argument) also keep every
    // symbol node, bound or not, for occurs().
    void syms(const Expr& root) {
        if (NodeInfo* i = known(root); i && i->has_syms) return;
        auto done = [&](const Expr& n) { NodeInfo* i = known(n); return i && i->has_syms; };
        std::vector<std::pair<Expr, bool>> stack{{root, false}};
        auto less = [](const Expr& a, const Expr& b) { return compare(a, b) < 0; };
        while (!stack.empty()) {
            auto [n, expanded] = stack.back();
            stack.pop_back();
            if (done(n)) continue;
            if (!expanded) {
                stack.push_back({n, true});
                for_children(n, [&](const Expr& k) {
                    if (!done(k)) stack.push_back({k, false});
                });
                continue;
            }
            std::vector<Expr> fs;
            bool binder = binds_symbol(n);
            if (n.kind() == Kind::Symbol) fs.push_back(n);
            for_children(n, [&](const Expr& k) { binder |= known(k)->binder; });
            if (binder) {
                fs = free_symbols(n);
                std::vector<const Node*> all;
                if (n.kind() == Kind::Symbol) all.push_back(n.get());
                for_children(n, [&](const Expr& k) {
                    NodeInfo& c = *known(k);
                    if (c.binder) all.insert(all.end(), c.all.begin(), c.all.end());
                    else for (const Expr& s : c.free) all.push_back(s.get());
                });
                std::sort(all.begin(), all.end());
                all.erase(std::unique(all.begin(), all.end()), all.end());
                NodeInfo& i = info(n);
                i.all = std::move(all);
                i.free = std::move(fs);
                i.binder = true;
                i.has_syms = true;
                continue;
            }
            for_children(n, [&](const Expr& k) {
                const std::vector<Expr>& cs = known(k)->free;
                if (cs.empty()) return;
                if (fs.empty()) {
                    fs = cs;
                    return;
                }
                std::vector<Expr> u;
                u.reserve(fs.size() + cs.size());
                std::set_union(fs.begin(), fs.end(), cs.begin(), cs.end(), std::back_inserter(u), less);
                fs.swap(u);
            });
            NodeInfo& i = info(n);
            i.free = std::move(fs);
            i.has_syms = true;
        }
    }
    const std::vector<Expr>& free_syms(const Expr& t) {
        syms(t);
        return known(t)->free;
    }
    // depends_on(t, s) for a symbol s: s occurs in t (bound occurrences too).
    bool occurs(const Expr& t, const Expr& s) {
        syms(t);
        const NodeInfo& i = *known(t);
        if (i.binder) return std::binary_search(i.all.begin(), i.all.end(), s.get());
        for (const Expr& x : i.free)
            if (x == s) return true;
        return false;
    }

    // Subtree flags, as the original single postorder pass computed them for the whole expression.
    uint8_t flags(const Expr& root) {
        if (NodeInfo* i = known(root); i && i->has_flags) return i->flags;
        auto done = [&](const Expr& n) { NodeInfo* i = known(n); return i && i->has_flags; };
        std::vector<std::pair<Expr, bool>> stack{{root, false}};
        while (!stack.empty()) {
            auto [n, expanded] = stack.back();
            stack.pop_back();
            if (done(n)) continue;
            if (!expanded) {
                stack.push_back({n, true});
                for_children(n, [&](const Expr& k) {
                    if (!done(k)) stack.push_back({k, false});
                });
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
            for_children(n, [&](const Expr& k) { f |= known(k)->flags; });
            NodeInfo& i = info(n);
            i.flags = f;
            i.has_flags = true;
        }
        return known(root)->flags;
    }

    const std::vector<Expr>& args(const Expr& n) {
        NodeInfo& i = info(n);
        if (!i.has_args) {
            i.args = args_view(n);
            i.has_args = true;
        }
        return i.args;
    }

    // This node's own proposals: the five operations, apart/collect in up to three symbols and
    // the pairwise merges of a sum.
    const std::vector<DAct>& local(const Expr& node) {
        {
            NodeInfo& i = info(node);
            if (i.has_local) return i.local;
        }
        static const Op kOps[] = {kExpand, kTogether, kCancel, kFactor, kFactorTerms};
        std::vector<DAct> out;
        Kind k = node.kind();
        if (k == Kind::Add || k == Kind::Mul || k == Kind::Pow) {
            for (Op op : kOps) out.push_back(DAct{op});
            if (k == Kind::Add) {
                std::vector<Expr> syms = free_syms(node);
                for (size_t s = 0; s < syms.size() && s < 3; ++s) {
                    out.push_back(DAct{kApart, kNoOp, -1, -1, syms[s].get()});
                    out.push_back(DAct{kCollect, kNoOp, -1, -1, syms[s].get()});
                }
                // Pairwise merges of terms with denominators, or sharing a symbol.
                std::vector<Expr> a = args(node);
                int pairs = 0;
                for (size_t i = 0; i < a.size() && pairs < 10; ++i)
                    for (size_t j = i + 1; j < a.size() && pairs < 10; ++j) {
                        bool fractions = has_denominator(a[i]) || has_denominator(a[j]);
                        bool shared = false;
                        if (!fractions) {   // (only read when there are no fractions)
                            std::vector<Expr> si = free_syms(a[i]);
                            for (auto& s : si)
                                if (occurs(a[j], s)) { shared = true; break; }
                        }
                        if (!fractions && !shared) continue;
                        out.push_back(DAct{kMergeTerms, kTogether, (int)i, (int)j});
                        if (!fractions) out.push_back(DAct{kMergeTerms, kFactor, (int)i, (int)j});
                        ++pairs;
                    }
            }
        }
        NodeInfo& i = info(node);
        i.local = std::move(out);
        i.has_local = true;
        return i.local;
    }
};

// Every generator of e (cache.gens) is a plain symbol: the lower bound of measure_floor then holds for the best
// state as it does for the input (a symbol an equal expression depends on must occur in it; a trigonometric atom
// could be traded for its partner).
bool symbol_gens(const Expr& e, SearchCache& cache) {
    long g = cache.gens(e);
    if (!cache.gen_simple[g]) return false;
    for (const Node* n : cache.gen_sets[g])
        if (Expr(n).kind() != Kind::Symbol) return false;
    return true;
}

// A proposal of the search with its occurrence: the path (in ActGen::arena) and the node it leads to.
struct GAct {
    DAct d;
    uint32_t off = 0, len = 0;
    const Expr* target = nullptr;   // the subexpression at the path (kept alive by the root and the cache)
    const DAct* src = nullptr;      // the node's own proposal this is a copy of (null for the whole-expression rewrites)
};
struct ActGen {
    std::vector<GAct> out;
    std::vector<int> arena;   // the paths
};

// The proposals of e, in the order of the search: whole-expression rewrites (assumption-guarded rules when a
// symbol has declarations, Pythagorean rewrites when squares of trig/hyperbolic functions occur), then breadth
// first over the occurrences, so the root's actions come first.
void gen_actions(const Expr& e, long max_candidates, SearchCache& cache, ActGen& g) {
    std::vector<GAct>& out = g.out;
    out.clear();
    g.arena.clear();
    {
        uint8_t f = cache.flags(e);
        auto whole = [&](Op op) { out.push_back(GAct{DAct{op}, 0, 0, &e}); };
        if (f & kAssume) whole(kAssumptions);
        if (f & kTrig) {
            whole(kTrigSin);
            whole(kTrigCos);
        }
        if (f & kHyper) {
            whole(kTrigSinh);
            whole(kTrigCosh);
        }
    }
    struct Front {
        const Expr* node;
        uint32_t off, len;
    };
    std::vector<Front> frontier{{&e, 0, 0}};
    for (size_t head = 0; head < frontier.size() && (long)out.size() < max_candidates; ++head) {
        const Front f = frontier[head];
        for (const DAct& a : cache.local(*f.node)) out.push_back(GAct{a, f.off, f.len, f.node, &a});
        const std::vector<Expr>& a = cache.args(*f.node);
        for (size_t i = 0; i < a.size(); ++i) {
            uint32_t off = (uint32_t)g.arena.size();
            for (uint32_t k = 0; k < f.len; ++k) {
                int v = g.arena[f.off + k];
                g.arena.push_back(v);
            }
            g.arena.push_back((int)i);
            frontier.push_back({&a[i], off, f.len + 1});
        }
    }
    if ((long)out.size() > max_candidates) out.resize(max_candidates);
}

std::vector<Action> default_actions_cached(const Expr& e, long max_candidates, SearchCache& cache) {
    ActGen g;
    gen_actions(e, max_candidates, cache, g);
    std::vector<Action> out;
    out.reserve(g.out.size());
    for (const GAct& a : g.out) out.push_back(to_action(a.d, g.arena.data() + a.off, a.len));
    return out;
}

}  // namespace

std::vector<Action> default_actions(const Expr& e, long max_candidates) {
    SearchCache cache;
    return default_actions_cached(e, max_candidates, cache);
}

namespace {

MoveResult op_try(const Expr& target, Op op, const Expr& var, SearchCache& cache);

// The value of a move, or the exception of a move that does not apply (as the uncached call would raise it:
// UnsupportedDomainError, or std::length_error for a result too large).
Expr value_or_throw(const MoveResult& r) {
    if (!r.value) {
        if (r.length) throw std::length_error("simplify: move result too large");
        throw UnsupportedDomainError("simplify: the move does not apply");
    }
    return r.value;
}

Expr op_cached(const Expr& target, Op op, const Expr& var, SearchCache& cache) {
    return value_or_throw(op_try(target, op, var, cache));
}

// Runs compute() with the search's exception policy: wall-clock and abort exceptions propagate, a length error
// and any other kernel error are a move that does not apply.
template <class F>
MoveResult guarded(F&& compute) {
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
    return r;
}

// Memo lookup: compute(), or the remembered value/failure of an earlier identical call.
template <class F>
Expr memo(SearchCache& cache, const MoveKey& key, F&& compute) {
    MoveResult* hit = cache.moves.find(key);
    if (!hit) {
        MoveResult r = guarded(compute);
        hit = cache.moves.emplace(key, std::move(r)).first;
    }
    return value_or_throw(*hit);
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
    MoveResult T;
    try {
        T = op_try(t, kTogether, Expr(), cache);
    } catch (const TimeBudgetExceeded&) {
        throw;
    } catch (const OperationAborted&) {
        throw;
    } catch (const std::exception&) {
        return key;
    }
    if (!T.value) return key;
    key.target = T.value;
    key.gens = g;
    return key;
}

std::pair<Expr, Expr> fraction_cached(const Expr& t, SearchCache& cache) {
    MoveKey key = canonical_key(t, cache);
    if (key.gens < 0) key.target = t;
    auto* hit = cache.fractions.find(key);
    if (!hit) {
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
        hit = cache.fractions.emplace(key, std::make_pair(std::move(r), length)).first;
    }
    if (!hit->first.first) {
        if (hit->second) throw std::length_error("simplify: move result too large");
        throw UnsupportedDomainError("simplify: the move does not apply");
    }
    return hit->first;
}

// denominator(t) != 1, by the shared fraction of t's canonical form (the same (n, d) as fraction(t); a failure is
// raised again by denominator(t) itself).
bool SearchCache::has_denominator(const Expr& t) {
    NodeInfo& i = info(t);
    if (!i.has_fractional) {
        bool f = false;
        if (!integral_polynomial(t)) {
            Expr den;
            try {
                den = fraction_cached(t, *this).second;
            } catch (const TimeBudgetExceeded&) {
                throw;
            } catch (const OperationAborted&) {
                throw;
            } catch (const Error&) {
                den = denominator(t);
            }
            f = !is_one(den);
        }
        NodeInfo& j = info(t);
        j.fractional = f;
        j.has_fractional = true;
        return f;
    }
    return i.fractional;
}

Expr factor_shared(const Expr& t, SearchCache& cache) {
    if (t.kind() == Kind::Mul)  // factor() tries the product path first (factor_product.cpp)
        if (auto r = factor_product_fast(t)) return *r;
    MoveKey key = canonical_key(t, cache);
    if (key.gens < 0) return factor(t);
    key.op = kFactor;
    return memo(cache, key, [&] { return factor(t); });
}

Expr apart_shared(const Expr& t, const Expr& v, SearchCache& cache) {
    // apart_impl(t, v, true) (tools.cpp) with its fraction and its tail shared.
    if (!v) return apply_op(t, "apart", v);
    check_same_context(t, v);
    if (v.kind() != Kind::Symbol) throw UnsupportedDomainError("apart: the variable must be a symbol");
    auto [num, den] = fraction_cached(t, cache);
    if (!depends_on(den, v)) return op_cached(t, kExpand, Expr(), cache);
    MoveKey key = canonical_key(t, cache);
    if (key.gens < 0) return apart_fraction(num, den, v, true);
    key.op = kApart;
    key.var = v;
    return memo(cache, key, [&] { return apart_fraction(num, den, v, true); });
}

// Shapes on which the rational moves are known in advance (checked on 8000 random cases against the kernel
// operations; atoms are symbols, constants and calls other than exp, coefficients rational):
//   monomial  c * a1^k1 * ... (integer k; also radicals of symbols and of positive rationals, x^(1/2), 2^(1/3)):
//             expand, together, factor and factor_terms return it unchanged;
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
    if (plain_atom(p.base) && is_integer_number(p.exp)) return true;
    // a radical atom: a symbol or a positive rational to a real fractional exponent (x^(1/2), 2^(1/3), y^(-2/3)); the
    // rational moves leave a monomial in these as well (19 000 random monomials over radicals, symbols, constants and
    // calls, and the four moves: no exception)
    if (p.exp.kind() != Kind::Number || !num_of(p.exp).is_real()) return false;
    if (p.base.kind() == Kind::Symbol) return true;
    return p.base.kind() == Kind::Number && num_of(p.base).is_real() && num_of(p.base).is_positive_real();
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
// A monomial no equal expression undercuts in leaf count: c * x1^k1 * ... with c a real number (a Rational costs
// 3 leaves: no form with a smaller count exists, since each factor is a symbol or a symbol to an integer power and
// every equal expression needs its symbols, the numbers and a head per power and per product). The search cannot
// improve such a state.
bool minimal_monomial(const Expr& t) {
    auto sym_power = [](const Expr& f) {
        if (f.kind() == Kind::Symbol) return true;
        if (f.kind() != Kind::Pow) return false;
        auto& p = as<PowNode>(f);
        return p.base.kind() == Kind::Symbol && is_integer_number(p.exp);
    };
    if (t.kind() == Kind::Pow) return sym_power(t);
    if (t.kind() != Kind::Mul) return false;
    auto& m = as<MulNode>(t);
    if (!rational_num(m.coeff)) return false;
    for (const Expr& f : m.factors)
        if (!sym_power(f)) return false;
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

// factor_terms (tools.cpp) of a product or a power with the recursion into the sums memoised per node: the
// same factors recur in many states. An unchanged operand list returns the node itself, as the rebuild of a
// canonical product (or power) from its own parts does.
Expr factor_terms_part(const Expr& e, SearchCache& cache) {
    switch (e.kind()) {
        case Kind::Add: return op_cached(e, kFactorTerms, Expr(), cache);
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            std::vector<Expr> fs;
            fs.reserve(m.factors.size() + 1);
            fs.push_back(Expr());
            bool same = true;
            for (const Expr& f : m.factors) {
                Expr g = factor_terms_part(f, cache);
                same = same && g == f;
                fs.push_back(std::move(g));
            }
            if (same) return e;
            fs[0] = number(e.ctx(), m.coeff);
            return mul(e.ctx(), fs);
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            Expr b = factor_terms_part(p.base, cache);
            return b == p.base ? e : pow(b, p.exp);
        }
        default: return e;
    }
}

// ---- Size bounds (W10-18) -------------------------------------------------------------------------------------
// The kernel moves have no cost bound of their own: a factorisation of a 14 000-leaf polynomial is one FLINT call that
// runs for minutes and gigabytes, and an expand or a Pythagorean rewrite of a large power of a sum builds 10^6 leaves.
// The search therefore refuses, deterministically and before computing, a move whose target or estimated result is
// beyond a limit (the move then "does not apply": the search goes on with its other moves), drops a computed result
// that grew beyond the limit, and stops (status "budget", best state so far) when the work done or the leaves kept
// exceed a budget that scales with the input. The limits are above every successful search of the corpora and of 200 000
// rule-database fuzz cases (docs/agents/w10-18b/NOTES.md has the largest values seen and the margins). The environment
// variable WOLFSYMB_SIMPLIFY_LIMITS (a test and calibration knob, read once per process; unset in normal use, so the
// defaults below are the behaviour) overrides them: a comma list in the order of SizeLimits' fields, empty fields
// keep the default, 0 disables a limit.
struct SizeLimits {
    double factor_leaves = 3000;      // factor, apart: leaves of the target
    double together_leaves = 10000;   // together, cancel
    double expand_terms = 1e5;        // expand, collect: estimated term count of the expanded target
    double result_abs = 20000;        // a result with more leaves than max(result_abs, result_growth * input) is dropped
    double result_growth = 10;
    double work_abs = 1e7;            // leaves of targets and results of the computed moves: max(work_abs, work_per_leaf * input)
    double work_per_leaf = 2000;
    double stored_abs = 2e6;          // leaves of the results kept: max(stored_abs, stored_per_leaf * input)
    double stored_per_leaf = 20;
    double session_work = 3e8;        // all searches of one simplify call (simplify_session): the work of their moves
    // factor of a target with at least factor_gens generators: gens^4 * (leaves of together(target)) beyond factor_cost
    // refuses the move. The leaf count alone does not predict fmpz_mpoly_factor, which runs for minutes and gigabytes
    // on numerators with 13-25 generators (the W10-15 zero-test sets); the number of generators does. (There is no
    // budget on the sum over a call: legitimate sessions sum to 3e10 over hundreds of calls that take microseconds.)
    double factor_cost = 1.5e8;
    double factor_gens = 8;           // the proxy is only computed for targets with at least this many generators
};

// The searches of one simplify call (the main search and the inner searches of the rule stage) share a work budget:
// simplify_session(true) opens it (nested calls join the outermost one), simplify_session(false) closes it. Outside a
// session only the per-search budgets apply. Thread-local: searches run on the calling thread.
thread_local int g_session_depth = 0;
thread_local double g_session_work = 0;

const SizeLimits& size_limits() {
    static const SizeLimits lim = [] {
        SizeLimits l;
        if (const char* env = std::getenv("WOLFSYMB_SIMPLIFY_LIMITS")) {
            double* f[] = {&l.factor_leaves, &l.together_leaves, &l.expand_terms, &l.result_abs, &l.result_growth,
                           &l.work_abs, &l.work_per_leaf, &l.stored_abs, &l.stored_per_leaf, &l.session_work,
                           &l.factor_cost, &l.factor_gens};
            std::string str(env);
            size_t i = 0, pos = 0;
            while (i < 12 && pos <= str.size()) {
                size_t comma = str.find(',', pos);
                if (comma == std::string::npos) comma = str.size();
                if (comma > pos) *f[i] = std::atof(str.substr(pos, comma - pos).c_str());
                ++i;
                pos = comma + 1;
            }
        }
        return l;
    }();
    return lim;
}

// Thrown when the work or kept-leaves budget of a search is exhausted: a TimeBudgetExceeded for every layer that
// already lets that one through; simplify() reports it as status "budget" (not "time": the budget is deterministic).
struct SearchSizeBudget : TimeBudgetExceeded {
    SearchSizeBudget() : TimeBudgetExceeded("simplify: search size budget exhausted") {}
};

// Upper bound of the number of terms of expand(n) over the atoms (calls and symbols), and of the largest such count
// over n's subterms (function arguments are expanded on their own): a product multiplies the counts, a sum adds them,
// a positive integer power of a sum with t terms has at most C(t + k - 1, k).
std::pair<double, double> expand_terms(const Expr& n, SearchCache& cache) {
    constexpr double kBig = 1e18;
    switch (n.kind()) {
        case Kind::Add: case Kind::Mul: case Kind::Pow: case Kind::Call: break;
        default: return {1, 1};
    }
    if (auto it = cache.terms.find(n); it != cache.terms.end()) return it->second;
    double t = 0, peak = 1;
    switch (n.kind()) {
        case Kind::Add:
            for (const Expr& a : as<AddNode>(n).terms) {
                auto [ta, pa] = expand_terms(a, cache);
                t += ta, peak = std::max(peak, pa);
            }
            break;
        case Kind::Mul:
            t = 1;
            for (const Expr& a : as<MulNode>(n).factors) {
                auto [ta, pa] = expand_terms(a, cache);
                t = std::min(kBig, t * ta), peak = std::max(peak, pa);
            }
            break;
        case Kind::Pow: {
            auto& p = as<PowNode>(n);
            auto [tb, pb] = expand_terms(p.base, cache);
            peak = pb;
            t = 1;
            if (tb > 1 && is_integer_number(p.exp) && num_of(p.exp).fits_si() && num_of(p.exp).get_si() > 1) {
                const double k = (double)num_of(p.exp).get_si();
                t = std::min(kBig, std::exp(std::lgamma(tb + k) - std::lgamma(k + 1) - std::lgamma(tb)));
            }
            break;
        }
        default: {  // Call
            t = 1;
            auto& call = as<CallNode>(n);
            for (const Expr& a : call.args) peak = std::max(peak, expand_terms(a, cache).second);
            break;
        }
    }
    peak = std::max(peak, t);
    cache.terms.emplace(n, std::make_pair(t, peak));
    return {t, peak};
}

// The cost proxy of factor(target): (generators of target)^4 * leaves of together(target), the size of the canonical
// numerator and denominator that fmpz_mpoly_factor works on; infinite when together(target) is itself too large.
// (Calibration: largest 4.9e7 on 1.7 million factor calls of the corpora and the fuzz, 5e8 and up on the targets
// that ran for minutes.) together is memoised and is the first step of factor anyway.
double factor_cost_proxy(const Expr& target, SearchCache& cache) {
    const double g = (double)cache.gen_sets[cache.gens(target)].size();
    if (g < size_limits().factor_gens) return 0;
    const MoveResult T = op_try(target, kTogether, Expr(), cache);
    if (T.value) return g * g * g * g * (double)leaf_count_cached(T.value, cache.leaves);
    return T.length ? HUGE_VAL : 0;   // too large to compute: infinite; another failure: not this check's business
}

// apply_op memoised per (node, operation, variable); cancel is together (poly.cpp), so they share entries.
// The result carries the failure of a move that does not apply (no exception).
MoveResult op_try(const Expr& target, Op op_in, const Expr& var, SearchCache& cache) {
    const Op op = op_in == kCancel ? kTogether : op_in;
    const bool uses_var = op == kApart || op == kCollect;
    MoveKey key{target, uses_var ? var : Expr(), (uint8_t)op, -1};
    if (MoveResult* hit = cache.moves.find(key)) return *hit;
    if ((cache.deadline_ticks++ & 3) == 0) check_deadline();
    const SizeLimits& lim = size_limits();
    const double tl = (double)leaf_count_cached(target, cache.leaves);
    double et = 0;
    if (op == kExpand || op == kCollect) {
        et = expand_terms(target, cache).second;
    }
    if (((op == kFactor || op == kApart) && lim.factor_leaves > 0 && tl > lim.factor_leaves) ||
        ((op == kTogether) && lim.together_leaves > 0 && tl > lim.together_leaves) ||
        ((op == kExpand || op == kCollect) && lim.expand_terms > 0 && et > lim.expand_terms) ||
        (op == kFactor && lim.factor_cost > 0 && factor_cost_proxy(target, cache) > lim.factor_cost)) {
        // too large to try: the move does not apply (memoised like any failure)
        MoveResult skip;
        skip.length = true;
        return *cache.moves.emplace(key, std::move(skip)).first;
    }
    if (cache.work > std::max(lim.work_abs, lim.work_per_leaf * (double)cache.root_leaves) ||
        (g_session_depth > 0 && lim.session_work > 0 && g_session_work > lim.session_work) ||
        cache.stored > std::max(lim.stored_abs, lim.stored_per_leaf * (double)cache.root_leaves))
        throw SearchSizeBudget();
    MoveResult r = guarded([&]() -> Expr {
        if ((op == kExpand || op == kTogether || op == kFactor || op == kFactorTerms) && plain_monomial(target))
            return target;
        if (op == kFactorTerms && target.kind() != Kind::Add) return factor_terms_part(target, cache);
        if (op == kFactor && plain_linear(target)) return op_cached(target, kFactorTerms, Expr(), cache);
        if (op == kFactor) return factor_shared(target, cache);
        if (op == kApart) return apart_shared(target, var, cache);
        if (op >= kTrigSin && op <= kTrigCosh) {   // "nothing to rewrite" is an empty value, not an exception
            std::optional<Expr> r = pythagoras_try(target, kOpNames[op] + 5);   // "trig_" + sin|cos|sinh|cosh
            return r ? *r : Expr();
        }
        if (op == kCollect && var) {   // collect expands first: share the expand move's value
            check_same_context(target, var);
            return collect_expanded(target, op_cached(target, kExpand, Expr(), cache), {var});
        }
        return apply_op(target, kOpNames[op], var);
    });
    if (r.value) {
        const double rl = (double)leaf_count_cached(r.value, cache.leaves);
        if (lim.result_abs > 0 && rl > std::max(lim.result_abs, lim.result_growth * (double)cache.root_leaves)) {
            r.value = Expr();   // grew beyond the limit: dropped like a result that is too large
            r.length = true;
        }
        cache.stored += rl;
        cache.work += rl;
        if (g_session_depth > 0) g_session_work += rl;
    }
    const double charge = op == kFactor ? tl * (1 + tl / 64) : tl;   // factor time grows like leaves^2 (measured, W10-18)
    cache.work += charge;
    if (g_session_depth > 0) g_session_work += charge;
    return *cache.moves.emplace(key, std::move(r)).first;
}

// replace_at (tools.cpp) with each rebuilt spine node memoised per (node, index, new child): the same
// subexpression results are put back into the same parents in many states.
Expr replace_at_rec_cached(const Expr& e, const int* path, size_t n, size_t k, const Expr& value, SearchCache& cache) {
    if (k == n) return value;
    int i = path[k];
    Expr arg;
    {
        const std::vector<Expr>& args = cache.args(e);
        if (i < 0 || i >= (int)args.size()) throw UnsupportedDomainError("path index out of range");
        arg = args[i];
    }
    Expr child = replace_at_rec_cached(arg, path, n, k + 1, value, cache);
    RebuildKey key{e, child, i};
    if (Expr* hit = cache.rebuilt.find(key)) return *hit;
    std::vector<Expr> a = cache.args(e);
    a[i] = child;
    Expr r = from_args(e, a);
    cache.rebuilt.emplace(key, r);
    return r;
}

Expr replace_at_cached(const Expr& e, const int* path, size_t n, const Expr& value, SearchCache& cache) {
    check_same_context(e, value);
    return replace_at_rec_cached(e, path, n, 0, value, cache);
}

// apply_action with the move's value memoised per (target node, move). A move that does not apply is
// remembered as such and returned as a failed result (the search treats it like the original exception,
// UnsupportedDomainError or std::length_error: the action does not apply). Wall-clock and abort exceptions are
// never memoised; malformed actions (not a move, a path or index out of range) still throw.
MoveResult apply_action_try(const Expr& e, const Action& a, SearchCache& cache) {
    check_move(a);
    Expr target = e;
    for (int i : a.path) {
        const std::vector<Expr>& args = cache.args(target);
        if (i < 0 || i >= (int)args.size()) throw UnsupportedDomainError("path index out of range");
        Expr next = args[i];
        target = std::move(next);
    }
    MoveResult value;
    if (a.op == "merge_terms") {
        // merge_terms (tools.cpp) with its inner operation memoised on the merged sum, which
        // recurs across states even when the enclosing sum is new.
        if (target.kind() != Kind::Add) throw UnsupportedDomainError("merge_terms: the target must be a sum");
        std::vector<Expr> picked, rest;
        {
            const std::vector<Expr>& args = cache.args(target);
            std::vector<bool> chosen(args.size(), false);
            for (int i : a.indices) {
                if (i < 0 || i >= (int)args.size()) throw UnsupportedDomainError("merge_terms: index out of range");
                if (chosen[i]) throw UnsupportedDomainError("merge_terms: repeated index");
                chosen[i] = true;
            }
            if (a.indices.size() < 2) throw UnsupportedDomainError("merge_terms: choose at least two terms");
            for (size_t i = 0; i < args.size(); ++i) (chosen[i] ? picked : rest).push_back(args[i]);
        }
        MoveResult inner = op_try(add(e.ctx(), picked), a.inner_op.empty() ? kTogether : op_code(a.inner_op), a.var, cache);
        if (!inner.value) return inner;
        rest.push_back(inner.value);
        value.value = add(e.ctx(), rest);
    } else {
        value = op_try(target, op_code(a.op), a.var, cache);
        if (!value.value) return value;
        if (value.value == target) {   // a move that leaves its target alone leaves the state alone
            value.value = e;
            return value;
        }
    }
    value.value = replace_at_cached(e, a.path.data(), a.path.size(), value.value, cache);
    return value;
}

// apply_action_try for a default proposal: `target` is the subexpression at the path (a sum for a merge).
MoveResult apply_dact_try(const Expr& e, const DAct& a, const Expr& target, const int* path, size_t plen, SearchCache& cache) {
    MoveResult value;
    if (a.op == kMergeTerms) {
        // (merge_terms of the pair i < j: its inner operation memoised on the merged sum)
        const std::vector<Expr>& args = cache.args(target);
        std::vector<Expr> rest;
        rest.reserve(args.size());
        for (size_t k = 0; k < args.size(); ++k)
            if ((int)k != a.i && (int)k != a.j) rest.push_back(args[k]);
        MoveResult inner = op_try(add(e.ctx(), std::vector<Expr>{args[a.i], args[a.j]}), a.inner, Expr(), cache);
        if (!inner.value) return inner;
        rest.push_back(inner.value);
        value.value = add(e.ctx(), rest);
        if (value.value == target) {   // the merge leaves the sum as it is
            value.value = e;
            value.same = true;
            return value;
        }
    } else {
        value = op_try(target, a.op, a.var ? Expr(a.var) : Expr(), cache);
        if (!value.value) return value;
        if (value.value == target) {   // a move that leaves its target alone leaves the state alone
            value.value = e;
            value.same = true;
            return value;
        }
    }
    value.value = replace_at_cached(e, path, plen, value.value, cache);
    return value;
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
        T = op_try(e, kTogether, Expr(), *cache).value;
    } catch (const TimeBudgetExceeded&) {
        throw;
    } catch (const std::exception&) {
        return 1;
    }
    if (!T) return 1;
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
    long depth=0;
    // The action that produced this state: a default proposal (act, with its path at path_pool[poff, poff + plen)) or,
    // for a strategy's own, the Action itself.
    DAct act;
    uint32_t poff = 0, plen = 0;
    std::unique_ptr<Action> legacy;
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

// formal_move for a default proposal.
bool formal_move_d(const Expr& e, const DAct& a, const int* path, size_t plen, SearchCache& cache) {
    auto formal = [](Op op) {
        return op == kExpand || op == kTogether || op == kCancel || op == kFactor || op == kFactorTerms || op == kApart ||
               op == kCollect;
    };
    if (!(a.op == kMergeTerms ? (a.inner == kNoOp || formal(a.inner)) : formal(a.op))) return false;
    auto rational_node = [](const Expr& n) {
        return n.kind() == Kind::Add || n.kind() == Kind::Mul || (n.kind() == Kind::Pow && is_integer_number(as<PowNode>(n).exp));
    };
    const Expr* n = &e;
    for (size_t k = 0; k < plen; ++k) {
        if (!rational_node(*n)) return false;
        const std::vector<Expr>& args = cache.args(*n);
        int i = path[k];
        if (i < 0 || i >= (int)args.size()) return false;
        n = &args[i];
    }
    return rational_node(*n);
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
        auto op = [&](Op name, const Expr& var) {
            if (optimal) return;
            try {
                put(op_try(x, name, var, cache).value);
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
        op(kFactorTerms, Expr());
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
                        if (cache.occurs(a[q], s)) { shared = true; break; }
                    if (!fractions && !shared) continue;
                    ++pairs;
                    for (Op inner : {kTogether, kFactor}) {
                        if (inner == kFactor && fractions) continue;
                        try {
                            Expr merged = op_cached(add(x.ctx(), {a[p], a[q]}), inner, Expr(), cache);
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
            op(kTrigSin, Expr());
            op(kTrigCos, Expr());
        }
        if ((f & kHyper) && (k == Kind::Add || whole)) {
            op(kTrigSinh, Expr());
            op(kTrigCosh, Expr());
        }
        if ((f & kAssume) && whole) op(kAssumptions, Expr());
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

void simplify_session(bool open) {
    if (open) {
        if (g_session_depth++ == 0) g_session_work = 0;
    } else if (g_session_depth > 0) {
        --g_session_depth;
    }
}

SimplifyResult simplify(const Expr& e, const SimplifyStrategy& strategy, const SimplifyOptions& options) {
    ScopedDeadline scope(options.seconds);
    const bool cached = !reference_mode();
    SearchCache cache;
    cache.root_leaves = leaf_count_cached(e, cache.leaves);
    std::vector<State> states;
    ActGen gen;
    ExprMap<long> seen;
    bool pruned=false, exhausted=false;
    std::priority_queue<QueueItem> frontier;
    long order = 0;
    auto key_of = [&](const Expr& x, double cost) {
        return cost + (strategy.estimate ? strategy.estimate(x) : 0.0);
    };
    double c0 = cached ? measure_cached(e, options.measure, cache) : measure(e, options.measure);
    size_t e_nodes = options.growth_factor > 0 ? stats(e).unique_nodes : 0;
    const bool floor_ok = cached && !strategy.propose && !strategy.apply && strategy.default_on_empty;
    const double floor = measure_floor(e, options.measure, floor_ok ? &cache : nullptr);
    std::vector<int> path_pool;   // the paths of the states' default proposals
    states.push_back(State{e, c0, -1});
    seen[e]=0;
    auto tie_of=[&](const Expr& value){return strategy.tie_key?strategy.tie_key(value):std::string();};
    frontier.push(QueueItem{key_of(e, c0), 0, order++, 0,tie_of(e)});
    bool best_minimal = false;   // the best state is a monomial no equal expression undercuts (minimal_monomial)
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
            if (cached && !strategy.accept && res.states > 0 && (states[best].cost <= floor || best_minimal)) {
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
                cache.moves.emplace(MoveKey{cur, Expr(), kTogether, -1}, MoveResult{states[item.state].together, false});
            }
            Expr cur_together;   // together(cur) when known, for the children
            long cur_gens = -1;
            if (cached && !strategy.apply) {
                cur_gens = cache.gens(cur);
                if (cache.gen_simple[cur_gens]) {
                    if (MoveResult* hit = cache.moves.find(MoveKey{cur, Expr(), kTogether, -1})) cur_together = hit->value;
                }
            }
            const bool fast = cached && !strategy.propose && !strategy.apply && strategy.default_on_empty;
            std::vector<Action> actions;
            if (strategy.propose) actions = strategy.propose(cur);
            if (!fast && actions.empty() && strategy.default_on_empty)
                actions = cached ? default_actions_cached(cur, options.max_candidates, cache) : default_actions(cur, options.max_candidates);
            // One action: its value, the state it makes, the bookkeeping. `legacy` actions (a strategy's own, or
            // the uncached search) are Actions; default proposals of the cached search are DActs. True: stop.
            auto consider = [&](auto&& compute, double prior, auto&& set_action, auto&& is_formal) -> bool {
                if (!cached || strategy.apply) check_deadline();   // cached: checked where a move is computed (op_try)
                if(options.max_actions>=0 && res.actions_attempted>=options.max_actions){res.status="budget";return true;}
                ++res.actions_attempted;
                Expr next;
                try {
                    next = compute();
                    if (!next && cached && !strategy.apply) {
                        pruned = true;   // the action does not apply here (a memoised failure)
                        return false;
                    }
                } catch (const TimeBudgetExceeded&) {
                    throw;
                } catch (const std::length_error&) {
                    pruned=true;return false;
                } catch (const Error&) {
                    pruned=true;return false;  // the action does not apply here
                }
                long depth=states[item.state].depth+1;
                auto previous=seen.find(next);if(previous!=seen.end() && (options.max_depth<0 || previous->second<=depth))return false;
                if(options.growth_factor>0 && stats(next).unique_nodes>e_nodes*options.growth_factor){pruned=true;return false;}
                seen[next]=depth;
                double cost = cached ? measure_cached(next, options.measure, cache) : measure(next, options.measure);
                long idx = (long)states.size();
                states.push_back(State{next, cost, item.state, depth});
                set_action(states.back());
                if (!cur_together) {   // the together move of this state may have been evaluated by now
                    if (cur_gens >= 0 && cache.gen_simple[cur_gens]) {
                        if (MoveResult* hit = cache.moves.find(MoveKey{cur, Expr(), kTogether, -1})) cur_together = hit->value;
                    }
                }
                if (cur_together && is_formal()) {
                    states.back().together = cur_together;
                    states.back().gens = cur_gens;
                }
                res.max_depth_reached=std::max(res.max_depth_reached,depth);
                frontier.push(QueueItem{key_of(next, cost), prior, order++, idx,tie_of(next)});
                if((!strategy.accept || strategy.accept(next)) && (goal_best<0 || cost<states[goal_best].cost))goal_best=idx;
                if (cost < states[best].cost) {  // first found wins ties: deterministic
                    best = idx;
                    best_at = res.states;
                    best_minimal = cached && !strategy.accept && options.measure == "leaf_count" &&
                                       (minimal_monomial(next) || (floor_ok && symbol_gens(next, cache) && cost <= measure_floor(next, options.measure, &cache)));
                    if (cached && !strategy.accept && (cost <= floor || best_minimal)) {
                        // The "optimal" exit below, taken without computing the rest of this state's moves: no
                        // later state can be strictly cheaper than the bound, so the answer is the same.
                        res.status = "optimal";
                        return true;
                    }
                }
                return false;
            };
            if (fast) {
                gen_actions(cur, options.max_candidates, cache, gen);
                for (size_t gi = 0; gi < gen.out.size(); ++gi) {
                    const GAct& g = gen.out[gi];
                    const int* path = gen.arena.data() + g.off;
                    if (g.src && g.src->noop) {   // known to leave its node alone: the action it would be is a repeat of the state
                        if (options.max_actions >= 0 && res.actions_attempted >= options.max_actions) {
                            res.status = "budget";
                            break;
                        }
                        ++res.actions_attempted;
                        continue;
                    }
                    if (consider([&] {
                                     MoveResult mr = apply_dact_try(cur, g.d, *g.target, path, g.len, cache);
                                     if (mr.same && g.src) g.src->noop = true;
                                     return mr.value;
                                 }, 0.0,
                                 [&](State& st) {
                                     st.act = g.d;
                                     st.poff = (uint32_t)path_pool.size();
                                     st.plen = g.len;
                                     path_pool.insert(path_pool.end(), path, path + g.len);
                                 },
                                 [&] { return formal_move_d(cur, g.d, path, g.len, cache); }))
                        break;
                }
            } else {
                for (const Action& a : actions) {
                    if (consider([&]() -> Expr {
                                     if (strategy.apply) return strategy.apply(cur, a);
                                     if (!cached) return apply_action(cur, a);
                                     return apply_action_try(cur, a, cache).value;
                                 },
                                 a.prior, [&](State& st) { st.legacy = std::make_unique<Action>(a); },
                                 [&] { return formal_move(cur, a, cache); }))
                        break;
                }
            }
            if(res.status=="budget" || res.status=="optimal")break;
        }
        exhausted=frontier.empty();
    } catch (const SearchSizeBudget&) {
        res.status = "budget";  // the size budget (SizeLimits): deterministic, the best state found so far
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
        rev.push_back(Step{states[s].legacy ? *states[s].legacy : to_action(states[s].act, path_pool.data() + states[s].poff, states[s].plen), states[s].expr, states[s].cost});
    res.trace.assign(rev.rbegin(), rev.rend());
    if (use_egraph && egr.best && egr.cost < res.cost_after) {   // the e-graph found a strictly cheaper form
        res.value = res.best_checked = egr.best;
        res.cost_after = egr.cost;
        res.trace.assign(1, Step{Action{{}, "egraph", {}, "", Expr(), 0}, egr.best, egr.cost});
    }
    return res;
}

}  // namespace wolfsymb
