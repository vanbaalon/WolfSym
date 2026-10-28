#include "simplify/valueprobe.hpp"

#include <vector>

#include "tools/tools.hpp"

namespace wolfsymb::simp {

namespace {

// symbol, or symbol ^ number
bool plain_atom(const Expr& x) {
    if (x.kind() == Kind::Symbol) return true;
    if (x.kind() == Kind::Pow) {
        const std::vector<Expr>& a = args(x);
        return a.size() == 2 && a[0].kind() == Kind::Symbol && a[1].kind() == Kind::Number;
    }
    return false;
}

// number * (product of plain atoms), at least one atom (nonzero, no pi)
bool plain_monomial(const Expr& x) {
    if (plain_atom(x)) return true;
    if (x.kind() != Kind::Mul) return false;
    bool any = false;
    for (const Expr& f : args(x)) {
        if (f.kind() == Kind::Number) continue;
        if (!plain_atom(f)) return false;
        any = true;
    }
    return any;
}

// a symbol-only argument that cannot be q*pi: a plain monomial, or a sum of plain monomials and numbers (the terms of a
// canonical sum are distinct, so it does not expand to 0)
bool plain_argument(const Expr& x) {
    if (plain_monomial(x)) return true;
    if (x.kind() != Kind::Add) return false;
    bool any = false;
    for (const Expr& t : args(x)) {
        if (t.kind() == Kind::Number) continue;
        if (!plain_monomial(t)) return false;
        any = true;
    }
    return any;
}

}  // namespace

std::pair<bool, bool> values_possible(const Expr& e, const HeadSet* sv_heads) {
    static const HeadSet* circular = heads_of_names({"sin", "cos", "tan", "sec", "csc", "cot"});
    static const HeadSet* inverse = heads_of_names({"asin", "acos", "atan"});
    bool sv = false, ex = false;
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty() && !(sv && ex)) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        const Kind k = x.kind();
        if (k != Kind::Add && k != Kind::Mul && k != Kind::Pow && k != Kind::Call) continue;
        if (!seen.insert(x).second) continue;
        const std::vector<Expr>& a = args(x);
        // The Python walks rebuild a node from its (walked) arguments whenever a repeated subexpression makes an argument
        // a different object, and the kernel's canonical form is not always stable under that: a node that does not
        // rebuild to itself counts as a possible change.
        try {
            if (!(from_args(x, a) == x)) sv = ex = true;
        } catch (...) {
            sv = ex = true;
        }
        if (k == Kind::Call) {
            const uint32_t id = call_name_id(x);
            if (circular->contains(id)) {
                if (a.size() != 1 || !plain_argument(a[0])) {
                    ex = true;
                    if (sv_heads->contains(id)) sv = true;
                }
            } else {
                if (sv_heads->contains(id)) sv = true;
                if (inverse->contains(id)) {
                    if (a.size() != 1 || a[0].kind() != Kind::Symbol) ex = true;
                } else if (call_name(x) == "polygamma") {
                    ex = true;
                }
            }
        }
        for (const Expr& c : a) stack.push_back(c);
    }
    return {sv, ex};
}

}  // namespace wolfsymb::simp
