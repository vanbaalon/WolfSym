// E-graphs over the hash-consed DAG (core plan C9 part 2, PLAN-V4 catalogue 087-088).
//
// An e-graph stores many equal expressions at once: e-classes (sets of equal expressions) whose members are
// e-nodes, an e-node being an operator applied to e-classes. Equality saturation (Tate, Stepp, Tatlock, Lerner,
// "Equality saturation: a new approach to optimization", POPL 2009) adds the right-hand sides of rewrites as new
// e-nodes and merges classes instead of replacing, so no rewrite order has to be chosen; the best member of the
// root class is extracted at the end. The data structure follows egg (Willsey, Nandi, Wang, Flatt, Tatlock,
// Panchekha, "egg: Fast and extensible equality saturation", POPL 2021; MIT licence, see NOTICE): union-find of
// class ids, a hash-cons of canonical e-nodes, and deferred rebuilding (congruence closure restored once per
// iteration instead of after every merge). Like egglog (Zhang, Wang, Flatt, Cao, Zucker, Rosario, Willsey, Tatlock,
// "Better together: unifying datalog and equality saturation", PLDI 2023; MIT) a class may carry analysis facts
// that merge by a lattice join; here the facts used by simplify (generator set of the rational canonical form) live
// in the client (cpp/tools/simplify.cpp), which merges classes whose canonical forms coincide.
//
// Design
//  * E-nodes mirror the argument view of the kernel (tools.hpp args_view): a sum's children are its constant and
//    its coefficient*term products, a product's its coefficient and factors, powers and calls their operands. An
//    atom (number, constant, symbol) is an e-node with no children whose signature is the hash-consed node itself.
//    Sums and products are orderless: their child ids are kept sorted, so equal multisets give one e-node.
//  * Every e-node remembers the concrete expression it was created from (`expr`): it supplies the shape for
//    rebuilding (from_args) and is the operand of rewrites applied to the node.
//  * add(e) adds an expression with all its subexpressions (memoised per DAG node) and returns its class.
//  * merge(a, b) unites two classes (the smaller id stays the representative, so ids are deterministic);
//    rebuild() restores the congruence invariant (equal canonical e-nodes are one node) by re-canonicalising
//    every node until no merge happens -- a full pass, which for the small graphs of simplify (hundreds of nodes)
//    is cheaper than maintaining parent lists.
//  * extract(cost) computes the cheapest expression of every class by a fixpoint over the e-nodes: the cost of an
//    e-node is the cost of the expression rebuilt (through the L0 builders) from the best expressions of its
//    children. For a cost additive over the tree (leaf count) this greedy bottom-up choice is optimal for trees;
//    the L0 builders may merge terms, so costs are measured on the built expression, never summed.
//  * apply_rules(rules) runs rw::Rule rewrites (cpp/rewrite/pattern.hpp) on the concrete expression of every e-node
//    and merges each right-hand side into the node's class (matching per node, not per class: the e-matching of the
//    pattern.hpp design note with each class choice point fixed to the node's own children).
// Everything is deterministic: nodes and classes are numbered in creation order and every loop runs in that order.
#pragma once

#include <cstdint>
#include <functional>
#include <limits>
#include <unordered_map>
#include <vector>

#include "expr/expr.hpp"
#include "rewrite/pattern.hpp"

namespace wolfsymb {
namespace eg {

using Id = uint32_t;
constexpr Id kNoClass = std::numeric_limits<Id>::max();

struct ENode {
    Kind kind = Kind::Number;
    const void* sig = nullptr;   // atoms: the node; calls: the head; sums, products and powers: null
    std::vector<Id> kids;        // canonical class ids (after rebuild); sorted for sums and products
    Expr expr;                   // the concrete expression the node was created from
    Id cls = kNoClass;           // the class it was added to (call find() for the current one)
    bool alive = true;           // false: a duplicate removed by rebuild()
};

struct Extracted {
    Expr expr;
    double cost = std::numeric_limits<double>::infinity();
    size_t node = SIZE_MAX;      // the e-node that gave it
};

class EGraph {
public:
    // Add an expression and its subexpressions; returns its (canonical) class.
    Id add(const Expr& e);
    // The class of an expression already added (kNoClass otherwise).
    Id lookup(const Expr& e);
    Id find(Id a) const;
    // Unite two classes; true when they were different. Call rebuild() before relying on congruence.
    bool merge(Id a, Id b);
    // Restore the congruence invariant; returns the number of merges it made.
    size_t rebuild();

    size_t num_nodes() const { return nodes_.size(); }
    size_t num_alive() const { return alive_; }
    size_t num_classes() const { return classes_; }
    const ENode& node(size_t i) const { return nodes_[i]; }
    Id class_of(size_t node) const { return find(nodes_[node].cls); }
    // Indices of the live e-nodes of a class (ascending).
    std::vector<size_t> nodes_of(Id c) const;

    // Cheapest expression of every class (indexed by canonical class id; other entries empty). The cost is
    // evaluated on rebuilt expressions; a node whose rebuild throws is skipped.
    std::vector<Extracted> extract(const std::function<double(const Expr&)>& cost) const;

    // Apply each rule (first condition-satisfying match per node and rule) to the concrete expression of every
    // live e-node that existed when the call started; merge the results. Returns the number of new merges.
    size_t apply_rules(const std::vector<rw::Rule>& rules);

private:
    struct Key {
        Kind kind;
        const void* sig;
        std::vector<Id> kids;
        bool operator==(const Key& o) const { return kind == o.kind && sig == o.sig && kids == o.kids; }
    };
    struct KeyHash {
        size_t operator()(const Key& k) const;
    };
    Key canonical_key(const ENode& n) const;

    mutable std::vector<Id> parent_;
    std::vector<ENode> nodes_;
    std::unordered_map<Key, size_t, KeyHash> hashcons_;
    ExprMap<Id> memo_;
    size_t alive_ = 0, classes_ = 0;
    bool dirty_ = false;
};

}  // namespace eg
}  // namespace wolfsymb
