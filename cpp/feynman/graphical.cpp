#include "feynman/graphical.hpp"

#include <algorithm>
#include <map>
#include <mutex>
#include <set>

#include "core/cite.hpp"
#include "core/deadline.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "mzv/reduce.hpp"
#include "poly/poly.hpp"
#include "polylog/svgpl.hpp"
#include "polylog/svhpl.hpp"

namespace wolfsymb::feynman {

namespace {

struct NotConstructible : Error {
    explicit NotConstructible(const std::string& m) : Error("UnsupportedDomainError", "E_NOT_CONSTRUCTIBLE", m) {}
};
struct Divergent : Error {
    explicit Divergent(const std::string& m) : Error("UnsupportedDomainError", "E_DIVERGENT", m) {}
};

std::recursive_mutex& mu() {
    static auto& m = *new std::recursive_mutex;
    return m;
}

Context* C() { return Context::default_context(); }
Expr Zs() { return symbol(C(), "gfZ"); }
Expr Zb() { return symbol(C(), "gfZbar"); }

using Graph = std::vector<GEdge>;  // edges sorted, each with sorted ends

bool external(const std::string& v) { return v == "0" || v == "1" || v == "z"; }

Graph normal(Graph g) {
    for (auto& e : g)
        if (e.second < e.first) std::swap(e.first, e.second);
    std::sort(g.begin(), g.end());
    return g;
}

// internal vertices renamed by their first appearance (a key for the memo; not a canonical form)
std::string graph_key(const Graph& g) {
    std::map<std::string, std::string> name;
    Graph h;
    for (auto e : normal(g)) {
        for (std::string* v : {&e.first, &e.second})
            if (!external(*v)) {
                auto it = name.emplace(*v, "i" + std::to_string(name.size())).first;
                *v = it->second;
            }
        h.push_back(e);
    }
    std::string s;
    for (auto& e : normal(h)) s += e.first + "-" + e.second + ";";
    return s;
}

std::set<std::string> internals(const Graph& g) {
    std::set<std::string> s;
    for (auto& e : g)
        for (auto* v : {&e.first, &e.second})
            if (!external(*v)) s.insert(*v);
    return s;
}

// f(phi(z)), phi one of "1-z", "1/z", "z/(z-1)": words by the tables of the punctured sphere, z and zb in the rest
Expr substitute_map(const Expr& f, const std::string& kind) {
    Context* ctx = C();
    Expr z = Zs(), zb = Zb(), one = ctx->one();
    Expr tz = symbol(ctx, "gfT"), tb = symbol(ctx, "gfTbar");
    auto phi = [&](const Expr& x) {
        if (kind == "1-z") return sub(one, x);
        if (kind == "1/z") return pow_si(x, -1);
        return div(x, sub(x, one));
    };
    // calls first replaced by placeholders, so that the rational part can be mapped
    std::vector<std::pair<Expr, Expr>> calls;
    Expr g = map_bottom_up(f, [&](const Expr& n, std::vector<Expr>& kids) -> Expr {
        Expr r = kids.empty() ? n : rebuild(n, kids);
        Expr x;
        SVWord w;
        long s;
        if (!sv_call(r, x, w, s) || !(x == z)) return r;
        for (auto& [c, p] : calls)
            if (c == r) return p;
        Expr p = symbol(ctx, "gfW" + std::to_string(calls.size()));
        calls.push_back({r, p});
        return p;
    });
    g = replace(replace(g, z, tz), zb, tb);
    g = replace(replace(g, tz, phi(z)), tb, phi(zb));
    for (auto& [c, p] : calls) {
        Expr x;
        SVWord w;
        long s;
        sv_call(c, x, w, s);
        Expr v = sv_transform(w, z, kind, "G");
        bool is_g = as<CallNode>(c).head->special == Special::SVMPL;  // sv_transform("G") maps svmpl(z, w)
        g = replace(g, p, is_g || s == 1 ? v : neg(v));
    }
    return g;
}

// Coefficients collected per svmpl word and in lowest terms
Expr tidy(const Expr& f) {
    Context* ctx = C();
    Expr z = Zs();
    std::map<std::string, std::pair<Expr, std::vector<Expr>>> by;
    Expr e = expand(sv_shuffle(f));
    auto put = [&](const Num& k, const Expr& t) {
        std::vector<Expr> fs = t.kind() == Kind::Mul ? as<MulNode>(t).factors : std::vector<Expr>{t};
        std::vector<Expr> rest{number(ctx, t.kind() == Kind::Mul ? k * as<MulNode>(t).coeff : k)}, heads;
        for (auto& g : fs) (g.kind() == Kind::Call && depends_on(g, z) ? heads : rest).push_back(g);
        Expr h = mul(ctx, heads);
        auto& slot = by[print_text(h, "core")];
        slot.first = h;
        slot.second.push_back(mul(ctx, rest));
    };
    if (e.kind() == Kind::Add) {
        auto& a = as<AddNode>(e);
        if (!a.constant.is_zero()) put(a.constant, ctx->one());
        for (size_t i = 0; i < a.terms.size(); ++i) put(a.coeffs[i], a.terms[i]);
    } else if (!is_zero(e)) {
        put(Num(1), e);
    }
    std::vector<Expr> out;
    for (auto& [k, s] : by) out.push_back(mul(factor(cancel(together(zeta_reduce(expand(add(ctx, s.second)))))), s.first));
    return add(ctx, out);
}

// lowest total degree of the expansion of e at 0, 1 (in t, tb) or infinity (in 1/z, 1/zb), over the terms i, j <= order
int low_degree(const Expr& e, const Expr& c, bool inf, int order) {
    int m = 1000;
    for (auto& t : svg_series_terms(e, Zs(), c, inf, order, Zb())) m = std::min(m, t.i + t.j);
    return m;
}

Expr append_edge(const Expr& f_old) {
    Context* ctx = C();
    Expr z = Zs(), zb = Zb(), d = sub(z, zb);
    Expr h = tidy(mul(d, f_old));
    for (const Expr& n : postorder(h))
        if (n.kind() == Kind::Pow && num_of(as<PowNode>(n).exp).compare(Num(0)) < 0 && depends_on(as<PowNode>(n).base, z) &&
            depends_on(as<PowNode>(n).base, zb) && is_zero(expand(replace(as<PowNode>(n).base, zb, z))))
            throw NotConstructible("graphical function: a primitive with a pole at z = zbar is needed (a product of graphical functions)");
    // convergence of the new vertex: f_old softer than |x|^-4 at 0, 1 and than |x|^-2 at infinity
    for (long p = 0; p <= 1; ++p)
        if (low_degree(h, integer(ctx, p), false, 3) < -2)
            throw Divergent("graphical function: divergence at x = " + std::to_string(p));
    if (low_degree(h, Expr(), true, 3) < 2) throw Divergent("graphical function: divergence at infinity");
    Expr F = neg(svg_integrate(svg_integrate(h, z, "z", zb), z, "zbar", zb));
    F = div(sub(F, svg_conjugate(F, z, zb)), integer(ctx, 2));
    // the homogeneous part p(z) - p(zb): no pure poles at 0, 1, no polynomial growth
    std::vector<Expr> fix;
    for (int point = 0; point < 3; ++point) {
        Expr c = point < 2 ? integer(ctx, point) : Expr();
        for (auto& t : svg_series_terms(F, z, c, point == 2, 0, zb)) {
            if (t.i >= 0 || t.j != 0 || t.log != 0) continue;
            auto local = [&](const Expr& x) { return point == 2 ? pow_si(x, -t.i) : pow_si(sub(x, c), t.i); };
            fix.push_back(mul(t.c, sub(local(z), local(zb))));
        }
    }
    F = tidy(sub(F, add(ctx, fix)));
    for (int point = 0; point < 3; ++point)
        if (low_degree(F, point < 2 ? integer(ctx, point) : Expr(), point == 2, 2) < 0)
            throw NotConstructible("graphical function: the double primitive has the wrong behaviour at 0, 1 or infinity");
    return tidy(div(F, d));
}

std::map<std::string, Expr>& memo() {
    static auto& m = *new std::map<std::string, Expr>;
    return m;
}
std::set<std::string>& failed() {
    static auto& m = *new std::set<std::string>;
    return m;
}

Expr edge_factor(const GEdge& e) {
    Expr z = Zs(), zb = Zb(), one = C()->one();
    if (e.first == "0" && e.second == "1") return one;
    if (e.first == "0") return pow_si(mul(z, zb), -1);
    return pow_si(mul(sub(z, one), sub(zb, one)), -1);
}

Expr solve(const Graph& g0, bool permute);

// int d^4x_z/pi^2 f over R^4: d^4x/pi^2 = -(z - zb)^2/2 d^2z/pi over the whole plane
Expr integrate_z4(const Expr& f) {
    Expr d = sub(Zs(), Zb());
    Expr integrand = tidy(div(mul(neg(pow_si(d, 2)), f), integer(C(), 2)));
    return zeta_reduce(expand(svg_plane_integral(integrand, Zs(), Zb())));
}

// A component attached to 0 and 1 only: a number, one internal vertex after the other tried as z
Expr constant_component(const Graph& c) {
    for (auto& v : internals(c)) {
        Graph h = c;
        for (auto& e : h)
            for (auto* x : {&e.first, &e.second})
                if (*x == v) *x = "z";
        try {
            return integrate_z4(solve(normal(h), true));
        } catch (const NotConstructible&) {
        } catch (const Error& ex) {
            if (ex.code() != "E_UNSUPPORTED_DOMAIN") throw;
        }
    }
    return Expr();
}

// vertex z with one edge, to an internal vertex: append
Expr by_append(const Graph& g) {
    std::string v;
    int n = 0;
    for (auto& e : g)
        if (e.first == "z" || e.second == "z") {
            ++n;
            v = e.first == "z" ? e.second : e.first;
        }
    if (n != 1 || external(v)) return Expr();
    Graph h;
    for (auto& e : g) {
        if (e.first == "z" || e.second == "z") continue;
        auto f = e;
        if (f.first == v) f.first = "z";
        if (f.second == v) f.second = "z";
        h.push_back(f);
    }
    return append_edge(solve(normal(h), true));
}

Expr solve(const Graph& g0, bool permute) {
    Context* ctx = C();
    check_deadline();
    Graph g = normal(g0);
    std::string key = graph_key(g) + (permute ? "p" : "");
    auto it = memo().find(key);
    if (it != memo().end()) return it->second;
    if (failed().count(key)) throw NotConstructible("graphical function: not constructible by appending edges");
    std::vector<Expr> factors;
    Graph rest;
    for (auto& e : g) {
        if (e.first == e.second) throw Divergent("graphical function: a self-loop");
        if (external(e.first) && external(e.second)) factors.push_back(edge_factor(e));
        else rest.push_back(e);
    }
    // components of the internal vertices
    std::map<std::string, std::string> root;
    for (auto& v : internals(rest)) root[v] = v;
    auto find = [&](std::string v) {
        while (root[v] != v) v = root[v];
        return v;
    };
    for (auto& e : rest)
        if (!external(e.first) && !external(e.second)) root[find(e.first)] = find(e.second);
    std::map<std::string, Graph> comps;
    for (auto& e : rest) comps[find(external(e.first) ? e.second : e.first)].push_back(e);
    try {
        for (auto& [r, c] : comps) {
            bool has_z = false;
            for (auto& e : c) has_z = has_z || e.first == "z" || e.second == "z";
            Expr f = has_z ? by_append(c) : constant_component(c);
            if (!f && (!permute || !has_z)) throw NotConstructible("graphical function: not constructible by appending edges");
            if (!f) {
                // permute the labels: F(x0, x1, xz) scales with weight N = edges - 2 internal vertices
                long N = (long)c.size() - 2 * (long)internals(c).size();
                struct Perm {
                    const char *a, *b, *kind;
                };
                for (auto& p : {Perm{"0", "z", "z/(z-1)"}, Perm{"1", "z", "1/z"}}) {
                    Graph h = c;
                    for (auto& e : h)
                        for (auto* v : {&e.first, &e.second}) {
                            if (*v == p.a) *v = p.b;
                            else if (*v == p.b) *v = p.a;
                        }
                    h = normal(h);
                    Expr k;
                    try {
                        k = by_append(h);
                    } catch (const NotConstructible&) {
                        continue;
                    }
                    if (!k) continue;
                    Expr z = Zs(), zb = Zb(), one = ctx->one();
                    Expr scale = std::string(p.a) == "0" ? mul(sub(one, z), sub(one, zb)) : mul(z, zb);
                    f = tidy(mul(pow_si(scale, -N), substitute_map(k, p.kind)));
                    break;
                }
            }
            if (!f) throw NotConstructible("graphical function: not constructible by appending edges");
            factors.push_back(f);
        }
    } catch (const NotConstructible&) {
        failed().insert(key);
        throw;
    }
    Expr r = factors.size() == 1 ? factors[0] : tidy(mul(ctx, factors));
    return memo().emplace(key, r).first->second;
}

}  // namespace

Expr graphical_append(const Expr& f_old, const Expr& z, const Expr& zb) {
    WOLFSYMB_CITE("Schnetz2014graphical");
    std::lock_guard<std::recursive_mutex> lock(mu());
    Expr conj = call(C()->builtin(Builtin::Conjugate), {z}, C());
    Expr f = replace(replace(replace(f_old, conj, Zb()), zb, Zb()), z, Zs());
    return replace(replace(append_edge(f), Zb(), zb), Zs(), z);
}

Expr graphical_function(const std::vector<GEdge>& edges, const Expr& z, const Expr& zb) {
    WOLFSYMB_CITE("Schnetz2014graphical");
    std::lock_guard<std::recursive_mutex> lock(mu());
    return replace(replace(solve(normal(edges), true), Zb(), zb), Zs(), z);
}

Expr phi4_period(const std::vector<std::pair<int, int>>& edges) {
    WOLFSYMB_CITE("Schnetz2010census");
    WOLFSYMB_CITE("Schnetz2014graphical");
    std::lock_guard<std::recursive_mutex> lock(mu());
    Context* ctx = C();
    std::map<int, int> deg;
    for (auto& [u, v] : edges) {
        if (u == v) throw Divergent("phi4_period: a self-loop");
        ++deg[u];
        ++deg[v];
    }
    auto E = edges;
    int missing = 0, top = 0;
    for (auto& [v, d] : deg) {
        missing += 4 - d;
        top = std::max(top, v);
    }
    bool complete = true;  // a vertex with more than four edges: the graph is used as it is, with infinity not a vertex
    for (auto& [v, d] : deg) complete = complete && d <= 4;
    if (!complete && E.size() != 2 * (deg.size() - 1))
        throw UnsupportedDomainError("phi4_period: the graph is not logarithmically divergent (edges != 2 (vertices - 1))");
    if (complete && missing) {
        if (missing != 4)
            throw UnsupportedDomainError("phi4_period: the graph is not logarithmically divergent (its completion needs 4 edges, not " +
                                         std::to_string(missing) + ")");
        for (auto& [v, d] : std::map<int, int>(deg))
            for (int i = d; i < 4; ++i) E.push_back({v, top + 1});
        deg[top + 1] = 4;
    }
    std::vector<int> V;
    for (auto& [v, d] : deg) V.push_back(v);
    if (V.size() < 3) throw UnsupportedDomainError("phi4_period: at least three vertices in the completed graph");
    if (V.size() == 3) return ctx->one();
    std::string last = "no choice of 0, 1, infinity, z is constructible";
    // choices in the order of the number of neighbours of z among 0, 1, infinity (more is simpler)
    struct Choice { int inf, zero, one, z, score; };
    std::vector<Choice> cs;
    const int none = top + 2;
    for (int a : complete ? V : std::vector<int>{none})
        for (int b : V)
            for (int c : V)
                for (int w : V) {
                    if (a == b || a == c || a == w || b >= c || b == w || c == w) continue;
                    int s = 0;
                    for (auto& [u, v] : E) {
                        int x = u == w ? v : v == w ? u : -1;
                        if (x == a || x == b || x == c) ++s;
                    }
                    cs.push_back({a, b, c, w, s});
                }
    std::stable_sort(cs.begin(), cs.end(), [](const Choice& x, const Choice& y) { return x.score > y.score; });
    for (auto& c : cs) {
        Graph g;
        for (auto& [u, v] : E) {
            if (u == c.inf || v == c.inf) continue;
            auto name = [&](int x) {
                return x == c.zero ? std::string("0") : x == c.one ? std::string("1") : x == c.z ? std::string("z") : "v" + std::to_string(x);
            };
            g.push_back({name(u), name(v)});
        }
        Expr f;
        try {
            f = solve(normal(g), true);
            return integrate_z4(f);
        } catch (const NotConstructible&) {
        } catch (const Error& ex) {
            if (ex.code() == "E_DIVERGENT") throw Divergent("phi4_period: the graph has a subdivergence");
            last = ex.what();
        }
    }
    throw NotConstructible("phi4_period: " + last);
}

}  // namespace wolfsymb::feynman
