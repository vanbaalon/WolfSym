#include "feynman/graph.hpp"

#include <algorithm>
#include <functional>
#include <map>
#include <set>

#include "core/cite.hpp"
#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"

namespace wolfsymb::feynman {

namespace {

int vertex_count(const std::vector<Edge>& edges) {
    int V = 0;
    for (auto& [u, v] : edges) {
        if (u < 1 || v < 1) throw UnsupportedDomainError("graph: vertices are numbered from 1");
        V = std::max({V, u, v});
    }
    return V;
}

void check_vars(const std::vector<Edge>& edges, const std::vector<Expr>& x) {
    if (x.size() != edges.size()) throw UnsupportedDomainError("graph: one Schwinger parameter per edge");
}

int find(std::vector<int>& p, int a) {
    while (p[a] != a) a = p[a] = p[p[a]];
    return a;
}

// every acyclic edge subset of size m; visit(in_forest, parent array)
void forests(const std::vector<Edge>& edges, int V, int m,
             const std::function<void(const std::vector<char>&, std::vector<int>&)>& visit) {
    std::vector<char> in(edges.size(), 0);
    std::function<void(size_t, int, std::vector<int>)> rec = [&](size_t i, int k, std::vector<int> p) {
        if (k == m) { visit(in, p); return; }
        if (edges.size() - i < (size_t)(m - k)) return;
        check_deadline();
        auto [u, v] = edges[i];
        int a = find(p, u), b = find(p, v);
        if (a != b) {
            std::vector<int> q = p;
            q[a] = b;
            in[i] = 1;
            rec(i + 1, k + 1, q);
            in[i] = 0;
        }
        rec(i + 1, k, p);
    };
    std::vector<int> p(V + 1);
    for (int i = 0; i <= V; ++i) p[i] = i;
    if (m >= 0) rec(0, 0, p);
}

Expr complement_monomial(Context* ctx, const std::vector<char>& in, const std::vector<Expr>& x) {
    std::vector<Expr> f;
    for (size_t e = 0; e < in.size(); ++e)
        if (!in[e]) f.push_back(x[e]);
    return mul(ctx, f);
}

Expr kinematic(const Expr& q2, const ExprMap<Expr>& kin) {
    Expr e = expand(q2);
    Context* ctx = e.ctx();
    auto one = [&](const Num& c, const Expr& t) {
        auto it = kin.find(t);
        return mul(number(ctx, c), it == kin.end() ? t : it->second);
    };
    std::vector<Expr> parts;
    if (e.kind() == Kind::Add) {
        auto& a = as<AddNode>(e);
        if (!a.constant.is_zero()) parts.push_back(number(ctx, a.constant));
        for (size_t i = 0; i < a.terms.size(); ++i) parts.push_back(one(a.coeffs[i], a.terms[i]));
    } else if (e.kind() == Kind::Mul && !as<MulNode>(e).coeff.is_one()) {
        auto& m = as<MulNode>(e);
        parts.push_back(one(m.coeff, mul(ctx, m.factors)));
    } else if (!is_zero(e)) {
        parts.push_back(one(Num(1), e));
    }
    return expand(add(ctx, parts));
}

}  // namespace

Expr graph_polynomial(const std::vector<Edge>& edges, const std::vector<Expr>& x) {
    WOLFSYMB_CITE("BognerWeinzierl2010");
    WOLFSYMB_CITE("Panzer2015HyperInt");
    check_vars(edges, x);
    Context* ctx = Context::default_context();
    int V = vertex_count(edges);
    std::vector<Expr> terms;
    forests(edges, V, V - 1, [&](const std::vector<char>& in, std::vector<int>&) { terms.push_back(complement_monomial(ctx, in, x)); });
    if (terms.empty()) throw UnsupportedDomainError("graph_polynomial: the graph is not connected");
    return add(ctx, terms);
}

Expr second_polynomial(const std::vector<Edge>& edges, const std::vector<Expr>& x,
                       const std::vector<std::pair<int, Expr>>& momenta, const std::vector<std::pair<Expr, Expr>>& kinematics,
                       const std::vector<Expr>& masses) {
    WOLFSYMB_CITE("BognerWeinzierl2010");
    WOLFSYMB_CITE("Panzer2015HyperInt");
    check_vars(edges, x);
    if (!masses.empty() && masses.size() != edges.size()) throw UnsupportedDomainError("second_polynomial: one mass per edge");
    Context* ctx = Context::default_context();
    int V = vertex_count(edges);
    for (auto& [v, p] : momenta) V = std::max(V, v);
    ExprMap<Expr> kin;
    for (auto& [k, val] : kinematics) kin[expand(k)] = val;
    std::vector<Expr> pv(V + 1, ctx->zero());
    for (auto& [v, p] : momenta) pv[v] = add(pv[v], p);
    std::vector<Expr> terms;
    forests(edges, V, V - 2, [&](const std::vector<char>& in, std::vector<int>& p) {
        int r = find(p, 1);
        std::vector<Expr> q;
        for (int v = 1; v <= V; ++v)
            if (find(p, v) == r) q.push_back(pv[v]);
        Expr qs = add(ctx, q);
        if (is_zero(qs)) return;
        Expr q2 = kinematic(mul(qs, qs), kin);
        if (!is_zero(q2)) terms.push_back(mul(q2, complement_monomial(ctx, in, x)));
    });
    Expr phi = add(ctx, terms);
    if (!masses.empty()) {
        std::vector<Expr> m;
        for (size_t e = 0; e < edges.size(); ++e) m.push_back(mul(x[e], pow_si(masses[e], 2)));
        phi = add(phi, mul(graph_polynomial(edges, x), add(ctx, m)));
    }
    return expand(phi);
}

Expr forest_polynomial(const std::vector<Edge>& edges, const std::vector<Expr>& x, const std::vector<std::vector<int>>& parts) {
    WOLFSYMB_CITE("BrownYeats2011");
    WOLFSYMB_CITE("Panzer2015HyperInt");
    check_vars(edges, x);
    if (parts.empty()) throw UnsupportedDomainError("forest_polynomial: give at least one part");
    Context* ctx = Context::default_context();
    int V = vertex_count(edges);
    for (auto& P : parts)
        for (int v : P) V = std::max(V, v);
    int k = (int)parts.size();
    std::vector<Expr> terms;
    forests(edges, V, V - k, [&](const std::vector<char>& in, std::vector<int>& p) {
        std::set<int> roots;
        for (auto& P : parts) {
            if (P.empty()) return;
            int r = find(p, P[0]);
            for (int v : P)
                if (find(p, v) != r) return;
            if (!roots.insert(r).second) return;
        }
        terms.push_back(complement_monomial(ctx, in, x));
    });
    return add(ctx, terms);
}

// ---------------------------------------------------------------- polynomial reduction

namespace {

using PolySet = std::vector<Expr>;  // sorted, unique, sign-normalised irreducibles

Expr normalise(const Expr& f) {
    Expr e = expand(f);
    if (e.kind() == Kind::Add) {
        auto& a = as<AddNode>(e);
        if (!a.coeffs.empty() && a.coeffs[0].is_negative_real()) return neg(e);
    } else if (e.kind() == Kind::Mul && as<MulNode>(e).coeff.is_negative_real()) {
        return neg(e);
    }
    return e;
}

void add_factors(const Expr& f, std::map<std::string, Expr>& out) {
    if (is_number(f) || is_zero(f)) return;
    Expr g = factor(f);
    std::vector<Expr> fs = g.kind() == Kind::Mul ? as<MulNode>(g).factors : std::vector<Expr>{g};
    for (auto b : fs) {
        if (b.kind() == Kind::Pow) b = as<PowNode>(b).base;
        if (is_number(b)) continue;
        Expr n = normalise(b);
        out.emplace(print_text(n, "surface"), n);
    }
}

PolySet to_set(const std::map<std::string, Expr>& m) {
    PolySet s;
    for (auto& [k, v] : m) s.push_back(v);
    return s;
}

bool linear_in(const PolySet& S, const Expr& x) {
    for (auto& f : S)
        if (degree(f, x) > 1) return false;
    return true;
}

PolySet reduce_step(const PolySet& S, const Expr& x) {
    std::vector<std::pair<Expr, Expr>> parts;  // (f^x, f_x)
    for (auto& f : S) {
        Expr fx0 = expand(replace(f, x, f.ctx()->zero()));
        Expr fx1 = expand(sub(f, fx0));
        fx1 = is_zero(fx1) ? fx1 : expand(div(fx1, x));
        parts.push_back({fx1, fx0});
    }
    std::map<std::string, Expr> out;
    for (auto& [a, b] : parts) {
        add_factors(a, out);
        add_factors(b, out);
    }
    for (size_t i = 0; i < parts.size(); ++i)
        for (size_t j = i + 1; j < parts.size(); ++j) {
            check_deadline();
            add_factors(expand(sub(mul(parts[i].first, parts[j].second), mul(parts[i].second, parts[j].first))), out);
        }
    return to_set(out);
}

PolySet intersect(const PolySet& a, const PolySet& b) {
    std::set<std::string> kb;
    for (auto& f : b) kb.insert(print_text(f, "surface"));
    PolySet r;
    for (auto& f : a)
        if (kb.count(print_text(f, "surface"))) r.push_back(f);
    return r;
}

struct Fubini {
    std::vector<Expr> vars;
    std::map<unsigned, std::optional<PolySet>> memo;
    explicit Fubini(const PolySet& S, std::vector<Expr> v) : vars(std::move(v)) { memo[0] = S; }
    const std::optional<PolySet>& get(unsigned mask) {
        auto it = memo.find(mask);
        if (it != memo.end()) return it->second;
        std::optional<PolySet> acc;
        for (size_t i = 0; i < vars.size(); ++i) {
            if (!(mask >> i & 1u)) continue;
            const auto& prev = get(mask & ~(1u << i));
            if (!prev || !linear_in(*prev, vars[i])) continue;
            PolySet r = reduce_step(*prev, vars[i]);
            acc = acc ? intersect(*acc, r) : r;
        }
        return memo.emplace(mask, acc).first->second;
    }
};

PolySet initial(const std::vector<Expr>& polys) {
    std::map<std::string, Expr> m;
    for (auto& f : polys) add_factors(f, m);
    return to_set(m);
}

}  // namespace

std::vector<ReductionSet> polynomial_reduction(const std::vector<Expr>& polys, const std::vector<Expr>& vars, bool fubini,
                                               int max_size) {
    WOLFSYMB_CITE("Brown2009massless");
    WOLFSYMB_CITE("Brown2009periods");
    WOLFSYMB_CITE("Panzer2015HyperInt");
    if (vars.size() > 20) throw UnsupportedDomainError("polynomial_reduction: at most 20 variables");
    PolySet S = initial(polys);
    std::vector<ReductionSet> out;
    if (!fubini) {
        std::optional<PolySet> cur = S;
        out.push_back({{}, true, S});
        for (size_t k = 0; k < vars.size(); ++k) {
            if (cur && linear_in(*cur, vars[k])) cur = reduce_step(*cur, vars[k]);
            else cur.reset();
            ReductionSet r{std::vector<Expr>(vars.begin(), vars.begin() + (long)k + 1), (bool)cur, cur ? *cur : PolySet{}};
            out.push_back(r);
        }
        return out;
    }
    Fubini F(S, vars);
    std::vector<unsigned> masks;
    for (unsigned m = 0; m < (1u << vars.size()); ++m)
        if (max_size < 0 || __builtin_popcount(m) <= max_size) masks.push_back(m);
    std::stable_sort(masks.begin(), masks.end(), [](unsigned a, unsigned b) { return __builtin_popcount(a) < __builtin_popcount(b); });
    for (unsigned m : masks) {
        const auto& s = F.get(m);
        ReductionSet r;
        for (size_t i = 0; i < vars.size(); ++i)
            if (m >> i & 1u) r.vars.push_back(vars[i]);
        r.defined = (bool)s;
        if (s) r.polys = *s;
        out.push_back(r);
    }
    return out;
}

std::vector<std::vector<Expr>> linear_reducible_orders(const std::vector<Expr>& polys, const std::vector<Expr>& vars, long limit) {
    WOLFSYMB_CITE("Brown2009massless");
    WOLFSYMB_CITE("Brown2009periods");
    WOLFSYMB_CITE("Panzer2015HyperInt");
    if (vars.size() > 20) throw UnsupportedDomainError("linear_reducible_orders: at most 20 variables");
    Fubini F(initial(polys), vars);
    std::vector<std::vector<Expr>> out;
    std::vector<Expr> cur;
    std::set<unsigned> dead;
    std::function<bool(unsigned)> dfs = [&](unsigned mask) -> bool {
        if (mask == (1u << vars.size()) - 1) {
            out.push_back(cur);
            return true;
        }
        if (dead.count(mask)) return false;
        const auto& S = F.get(mask);
        bool any = false;
        if (S)
            for (size_t i = 0; i < vars.size(); ++i) {
                if (mask >> i & 1u) continue;
                if (!linear_in(*S, vars[i])) continue;
                cur.push_back(vars[i]);
                any = dfs(mask | (1u << i)) || any;
                cur.pop_back();
                if (limit > 0 && (long)out.size() >= limit) return true;
            }
        if (!any) dead.insert(mask);
        return any;
    };
    dfs(0);
    return out;
}

}  // namespace wolfsymb::feynman
