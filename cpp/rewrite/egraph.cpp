#include "rewrite/egraph.hpp"

#include <algorithm>

#include "tools/tools.hpp"

namespace wolfsymb {
namespace eg {

namespace {

bool orderless(Kind k) { return k == Kind::Add || k == Kind::Mul; }

bool is_atom(const Expr& e) {
    Kind k = e.kind();
    return k == Kind::Number || k == Kind::Symbol || k == Kind::Constant;
}

}  // namespace

size_t EGraph::KeyHash::operator()(const Key& k) const {
    size_t h = std::hash<const void*>()(k.sig) ^ ((size_t)k.kind * 0x9e3779b97f4a7c15ULL);
    for (Id i : k.kids) h ^= (size_t)i + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
    return h;
}

Id EGraph::find(Id a) const {
    Id r = a;
    while (parent_[r] != r) r = parent_[r];
    while (parent_[a] != r) {   // path compression
        Id next = parent_[a];
        parent_[a] = r;
        a = next;
    }
    return r;
}

EGraph::Key EGraph::canonical_key(const ENode& n) const {
    Key k{n.kind, n.sig, n.kids};
    for (Id& i : k.kids) i = find(i);
    if (orderless(n.kind)) std::sort(k.kids.begin(), k.kids.end());
    return k;
}

Id EGraph::lookup(const Expr& e) {
    auto it = memo_.find(e);
    return it == memo_.end() ? kNoClass : find(it->second);
}

Id EGraph::add(const Expr& e) {
    if (auto it = memo_.find(e); it != memo_.end()) return find(it->second);
    ENode n;
    n.kind = e.kind();
    n.expr = e;
    if (is_atom(e)) {
        n.sig = e.get();
    } else {
        if (n.kind == Kind::Call) n.sig = as<CallNode>(e).head;
        for (const Expr& a : args_view(e)) n.kids.push_back(add(a));
    }
    Key k = canonical_key(n);
    if (auto it = hashcons_.find(k); it != hashcons_.end()) {
        Id c = find(nodes_[it->second].cls);
        memo_.emplace(e, c);
        return c;
    }
    n.kids = k.kids;
    Id c = (Id)parent_.size();
    parent_.push_back(c);
    n.cls = c;
    nodes_.push_back(std::move(n));
    hashcons_.emplace(std::move(k), nodes_.size() - 1);
    memo_.emplace(e, c);
    ++alive_;
    ++classes_;
    return c;
}

bool EGraph::merge(Id a, Id b) {
    a = find(a);
    b = find(b);
    if (a == b) return false;
    if (b < a) std::swap(a, b);
    parent_[b] = a;   // the older class stays the representative
    --classes_;
    dirty_ = true;
    return true;
}

size_t EGraph::rebuild() {
    size_t merges = 0;
    while (dirty_) {
        dirty_ = false;
        hashcons_.clear();
        for (size_t i = 0; i < nodes_.size(); ++i) {
            ENode& n = nodes_[i];
            if (!n.alive) continue;
            Key k = canonical_key(n);
            auto it = hashcons_.find(k);
            if (it != hashcons_.end()) {
                // Congruent to an earlier node: one e-node, and its two classes are one class.
                if (merge(nodes_[it->second].cls, n.cls)) ++merges;
                n.alive = false;
                --alive_;
                continue;
            }
            n.kids = k.kids;
            hashcons_.emplace(std::move(k), i);
        }
    }
    return merges;
}

std::vector<size_t> EGraph::nodes_of(Id c) const {
    c = find(c);
    std::vector<size_t> out;
    for (size_t i = 0; i < nodes_.size(); ++i)
        if (nodes_[i].alive && find(nodes_[i].cls) == c) out.push_back(i);
    return out;
}

std::vector<Extracted> EGraph::extract(const std::function<double(const Expr&)>& cost) const {
    std::vector<Extracted> best(parent_.size());
    // Bottom-up fixpoint: a node is evaluated once all its children have a best expression; a class's best only
    // changes to a strictly cheaper one (ties keep the earlier node), so the loop terminates.
    bool changed = true;
    std::vector<Expr> args;
    // The children's best expressions each node was last evaluated with: re-evaluated only when one changed.
    std::vector<std::vector<const Node*>> used(nodes_.size());
    std::vector<const Node*> ptrs;
    while (changed) {
        changed = false;
        for (size_t i = 0; i < nodes_.size(); ++i) {
            const ENode& n = nodes_[i];
            if (!n.alive) continue;
            Id c = find(n.cls);
            Expr x;
            if (n.kids.empty()) {
                if (!used[i].empty()) continue;
                used[i].push_back(n.expr.get());
                x = n.expr;
            } else {
                args.clear();
                ptrs.clear();
                bool ready = true;
                for (Id k : n.kids) {
                    const Extracted& b = best[find(k)];
                    if (!b.expr) { ready = false; break; }
                    args.push_back(b.expr);
                    ptrs.push_back(b.expr.get());
                }
                if (!ready || ptrs == used[i]) continue;
                used[i] = ptrs;
                try {
                    x = from_args(n.expr, args);
                } catch (const std::exception&) {
                    continue;
                }
            }
            double v = cost(x);
            if (v < best[c].cost) {
                best[c] = Extracted{x, v, i};
                changed = true;
            }
        }
    }
    return best;
}

size_t EGraph::apply_rules(const std::vector<rw::Rule>& rules) {
    size_t merges = 0, n = nodes_.size();
    for (size_t i = 0; i < n; ++i) {
        if (!nodes_[i].alive || nodes_[i].kids.empty()) continue;
        Expr v = nodes_[i].expr;
        for (const rw::Rule& r : rules) {
            Expr out;
            rw::for_each_match(r.lhs, v, [&](const rw::Bindings& b) {
                if (r.cond && !r.cond(b)) return true;
                out = r.fn ? r.fn(b, v.ctx()) : rw::instantiate(r.rhs, b, v.ctx());
                return false;
            });
            if (out && merge(nodes_[i].cls, add(out))) ++merges;
        }
    }
    rebuild();
    return merges;
}

}  // namespace eg
}  // namespace wolfsymb
