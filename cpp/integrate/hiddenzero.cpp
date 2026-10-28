// Candidates for hidden zeros in an integrand (W10-21): see risch.hpp and python/wolfsymb/risch.py clear_hidden_zeros.
// A sum whose terms, grouped by their x-dependent part (the x-free terms and the number form one group), contain a group
// of two or more terms with a function call, a constant (pi, e, ...) or a radical (a power with a non-integer exponent)
// may be zero through a relation among constants that the kernel does not canonicalise (log(4) - 2 log(2),
// cos(4) - 2 cos(2)^2 + 1). Only such sums are zero-tested by the caller; this predicate is the cheap filter in front of it.
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "integrate/risch.hpp"

namespace wolfsymb::risch {

namespace {

struct Scan {
    const Expr& x;
    std::unordered_map<const Node*, bool> dep, atom;
    std::unordered_set<const Node*> seen;

    explicit Scan(const Expr& x_) : x(x_) {}

    bool depends(const Expr& e) {
        if (e == x) return true;
        auto it = dep.find(e.get());
        if (it != dep.end()) return it->second;
        bool r = false;
        switch (e.kind()) {
            case Kind::Call:
                for (auto& a : as<CallNode>(e).args) r = r || depends(a);
                break;
            case Kind::Pow:
                r = depends(as<PowNode>(e).base) || depends(as<PowNode>(e).exp);
                break;
            case Kind::Mul:
                for (auto& f : as<MulNode>(e).factors) r = r || depends(f);
                break;
            case Kind::Add:
                for (auto& t : as<AddNode>(e).terms) r = r || depends(t);
                break;
            default:
                break;
        }
        dep[e.get()] = r;
        return r;
    }

    // risch._relation_atoms: a call, a constant, or a power whose exponent is not an integer number.
    bool has_atom(const Expr& e) {
        auto it = atom.find(e.get());
        if (it != atom.end()) return it->second;
        bool r = false;
        switch (e.kind()) {
            case Kind::Call:
            case Kind::Constant:
                r = true;
                break;
            case Kind::Pow:
                r = !is_integer_number(as<PowNode>(e).exp) || has_atom(as<PowNode>(e).base);
                break;
            case Kind::Mul:
                for (auto& f : as<MulNode>(e).factors) r = r || has_atom(f);
                break;
            case Kind::Add:
                for (auto& t : as<AddNode>(e).terms) r = r || has_atom(t);
                break;
            default:
                break;
        }
        atom[e.get()] = r;
        return r;
    }

    bool add_candidate(const Expr& e) {
        const auto& a = as<AddNode>(e);
        // group key: the dependent factors of a term (a vector of nodes); the empty key is the x-free group
        struct G {
            int n = 0;
            bool atom = false;
        };
        std::vector<std::pair<std::vector<const Node*>, G>> groups;
        auto slot = [&](std::vector<const Node*>&& key) -> G& {
            for (auto& g : groups)
                if (g.first == key) return g.second;
            groups.emplace_back(std::move(key), G{});
            return groups.back().second;
        };
        if (!a.constant.is_zero()) slot({}).n++;
        for (const Expr& t : a.terms) {
            std::vector<const Node*> key;
            bool at = false;
            if (!depends(t)) {
                at = has_atom(t);
            } else if (t.kind() == Kind::Mul) {
                for (auto& f : as<MulNode>(t).factors) {
                    if (depends(f)) key.push_back(f.get());
                    else at = at || has_atom(f);
                }
            } else {
                key.push_back(t.get());
            }
            G& g = slot(std::move(key));
            g.n++;
            g.atom = g.atom || at;
        }
        for (auto& g : groups)
            if (g.second.n >= 2 && g.second.atom) return true;
        return false;
    }

    bool walk(const Expr& e) {
        if (!seen.insert(e.get()).second) return false;
        switch (e.kind()) {
            case Kind::Call:
                for (auto& a : as<CallNode>(e).args)
                    if (walk(a)) return true;
                return false;
            case Kind::Pow:
                return walk(as<PowNode>(e).base) || walk(as<PowNode>(e).exp);
            case Kind::Mul:
                for (auto& f : as<MulNode>(e).factors)
                    if (walk(f)) return true;
                return false;
            case Kind::Add:
                for (auto& t : as<AddNode>(e).terms)
                    if (walk(t)) return true;
                return add_candidate(e);
            default:
                return false;
        }
    }
};

}  // namespace

bool has_hidden_zero_candidates(const Expr& f, const Expr& x) {
    Scan s(x);
    return s.walk(f);
}

}  // namespace wolfsymb::risch
