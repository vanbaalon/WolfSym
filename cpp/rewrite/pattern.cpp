#include "rewrite/pattern.hpp"

#include <algorithm>
#include <deque>
#include <stdexcept>
#include <type_traits>

#include "tools/rewrite.hpp"

namespace wolfsymb::rw {

// ---------------------------------------------------------------- constraints

const char* type_name(Type t) {
    switch (t) {
        case Type::Any: return "any";
        case Type::Integer: return "integer";
        case Type::Rational: return "rational";
        case Type::Real: return "real";
        case Type::Number: return "number";
        case Type::Positive: return "positive";
        case Type::Negative: return "negative";
        case Type::Nonnegative: return "nonnegative";
        case Type::Nonzero: return "nonzero";
        case Type::Symbol: return "symbol";
        case Type::Atom: return "atom";
        case Type::NonNumber: return "nonnumber";
    }
    return "any";
}

std::optional<Type> type_from_name(const std::string& s) {
    static const Type all[] = {Type::Any,      Type::Integer, Type::Rational, Type::Real,   Type::Number, Type::Positive,
                               Type::Negative, Type::Nonnegative, Type::Nonzero, Type::Symbol, Type::Atom,  Type::NonNumber};
    for (Type t : all)
        if (s == type_name(t)) return t;
    return std::nullopt;
}

static bool type_ok(Type t, const Expr& e) {
    switch (t) {
        case Type::Any: return true;
        case Type::Integer: return is_number(e) && num_of(e).is_integer();
        case Type::Rational: return is_number(e) && num_of(e).is_real();
        case Type::Real: return is_known_real(e);
        case Type::Number: return is_number(e);
        case Type::Positive: return known_sign(e) > 0;
        case Type::Negative: return known_sign(e) < 0;
        case Type::Nonnegative:
            if (known_sign(e) > 0) return true;
            if (is_number(e)) return num_of(e).is_real() && !num_of(e).is_negative_real();
            return e.kind() == Kind::Symbol && (as<SymbolNode>(e).assumptions & (kNonnegative | kPositive));
        case Type::Nonzero:
            if (known_sign(e) != 0) return true;
            return e.kind() == Kind::Symbol && (as<SymbolNode>(e).assumptions & (kNonzero | kPositive | kNegative));
        case Type::Symbol: return e.kind() == Kind::Symbol;
        case Type::Atom: return e.kind() == Kind::Number || e.kind() == Kind::Constant || e.kind() == Kind::Symbol;
        case Type::NonNumber: return !is_number(e);
    }
    return true;
}

bool satisfies(const Constraint& c, const Expr& e) {
    if (c.kind && e.kind() != *c.kind) return false;
    if (c.head && !(e.kind() == Kind::Call && as<CallNode>(e).head == c.head)) return false;
    if (!c.head_name.empty() &&
        !(e.kind() == Kind::Call && !as<CallNode>(e).head->is_derivative() && as<CallNode>(e).head->name == c.head_name))
        return false;
    if (c.type != Type::Any && !type_ok(c.type, e)) return false;
    if (c.test && !c.test(e)) return false;
    return true;
}

// ---------------------------------------------------------------- builders

static PatPtr node(Pat&& p) { return std::make_shared<const Pat>(std::move(p)); }

PatPtr p_lit(const Expr& e) {
    Pat p;
    p.kind = PKind::Lit;
    p.lit = e;
    return node(std::move(p));
}
PatPtr p_blank(const std::string& name, Constraint c) {
    Pat p;
    p.kind = PKind::Blank;
    p.name = name;
    p.con = std::move(c);
    return node(std::move(p));
}
PatPtr p_seq(const std::string& name, int min_len, Constraint c) {
    if (min_len != 0 && min_len != 1) throw std::invalid_argument("a sequence pattern takes min_len 0 or 1");
    Pat p;
    p.kind = PKind::Seq;
    p.name = name;
    p.min_len = min_len;
    p.con = std::move(c);
    return node(std::move(p));
}
PatPtr p_call_named(const std::string& head_name, std::vector<PatPtr> args) {
    Pat p;
    p.kind = PKind::Call;
    p.head_name = head_name;
    p.args = std::move(args);
    return node(std::move(p));
}
PatPtr p_call(const Head* head, std::vector<PatPtr> args) {
    Pat p;
    p.kind = PKind::Call;
    p.head = head;
    p.args = std::move(args);
    return node(std::move(p));
}
static PatPtr p_ac(PKind k, std::vector<PatPtr> args) {
    Pat p;
    p.kind = k;
    for (auto& a : args) {  // flat: a nested sum inside a sum pattern is spliced
        if (a->kind == k) p.args.insert(p.args.end(), a->args.begin(), a->args.end());
        else p.args.push_back(std::move(a));
    }
    return node(std::move(p));
}
PatPtr p_add(std::vector<PatPtr> args) { return p_ac(PKind::Add, std::move(args)); }
PatPtr p_mul(std::vector<PatPtr> args) { return p_ac(PKind::Mul, std::move(args)); }
PatPtr p_pow(PatPtr base, PatPtr exp) {
    Pat p;
    p.kind = PKind::Pow;
    p.args = {std::move(base), std::move(exp)};
    return node(std::move(p));
}
PatPtr p_cond(PatPtr q, CondFn cond) {
    Pat p;
    p.kind = PKind::Cond;
    p.args = {std::move(q)};
    p.cond = std::move(cond);
    return node(std::move(p));
}

std::vector<Expr> term_view(const Expr& e) {
    Context* c = e.ctx();
    std::vector<Expr> r;
    if (e.kind() == Kind::Add) {
        auto& a = as<AddNode>(e);
        r.reserve(a.terms.size() + 1);
        if (!a.constant.is_zero()) r.push_back(number(c, a.constant));
        for (size_t i = 0; i < a.terms.size(); ++i) r.push_back(scale(a.coeffs[i], a.terms[i]));
    } else if (e.kind() == Kind::Mul) {
        auto& m = as<MulNode>(e);
        r.reserve(m.factors.size() + 1);
        if (!m.coeff.is_one()) r.push_back(number(c, m.coeff));
        r.insert(r.end(), m.factors.begin(), m.factors.end());
    }
    return r;
}

PatPtr pattern_from_expr(const Expr& e, const std::vector<std::pair<std::string, VarSpec>>& vars) {
    auto conv = [&](const Expr& x, auto&& self) -> PatPtr {
        switch (x.kind()) {
            case Kind::Symbol: {
                const std::string& n = as<SymbolNode>(x).name;
                for (auto& [vn, spec] : vars)
                    if (vn == n) return spec.is_seq ? p_seq(n, spec.min_len, spec.con) : p_blank(n, spec.con);
                return p_lit(x);
            }
            case Kind::Add:
            case Kind::Mul: {
                std::vector<PatPtr> args;
                for (const Expr& t : term_view(x)) args.push_back(self(t, self));
                return x.kind() == Kind::Add ? p_add(std::move(args)) : p_mul(std::move(args));
            }
            case Kind::Pow: return p_pow(self(as<PowNode>(x).base, self), self(as<PowNode>(x).exp, self));
            case Kind::Call: {
                std::vector<PatPtr> args;
                for (const Expr& t : as<CallNode>(x).args) args.push_back(self(t, self));
                return p_call(as<CallNode>(x).head, std::move(args));
            }
            default: return p_lit(x);
        }
    };
    return conv(e, conv);
}

// ---------------------------------------------------------------- bindings

const Binding* Bindings::find(const std::string& name) const {
    if (!names_) return nullptr;
    for (size_t i = 0; i < names_->size(); ++i)
        if ((*names_)[i] == name) return slots_[i].bound ? &slots_[i] : nullptr;
    return nullptr;
}

static Expr combine(const Binding& s, Context* ctx, const std::string& name) {
    if (!s.is_seq) return s.one;
    if (s.ac && *s.ac == Kind::Add) return s.items.size() == 1 ? s.items[0] : add(ctx, s.items);
    if (s.ac && *s.ac == Kind::Mul) return s.items.size() == 1 ? s.items[0] : mul(ctx, s.items);
    if (s.items.size() == 1) return s.items[0];
    throw std::invalid_argument("sequence variable '" + name + "' is used where one expression is needed");
}

Expr Bindings::value(const std::string& name, Context* ctx) const {
    const Binding* s = find(name);
    if (!s) throw std::invalid_argument("variable '" + name + "' is not bound");
    return combine(*s, ctx, name);
}

std::vector<Expr> Bindings::values(const std::string& name) const {
    const Binding* s = find(name);
    if (!s) throw std::invalid_argument("variable '" + name + "' is not bound");
    if (s->is_seq) return s->items;
    return {s->one};
}

// ---------------------------------------------------------------- compilation

static PatPtr compile(const PatPtr& p, std::vector<std::string>& names, bool closed, bool in_args) {
    if (p->kind == PKind::Seq && !in_args)
        throw std::invalid_argument("a sequence pattern '" + p->name + "' is only allowed among the arguments of a call, sum or product");
    auto q = std::make_shared<Pat>(*p);
    if (p->kind == PKind::Blank || p->kind == PKind::Seq) {
        q->slot = -1;
        if (!p->name.empty()) {
            auto it = std::find(names.begin(), names.end(), p->name);
            if (it == names.end()) {
                if (closed) throw std::invalid_argument("template variable '" + p->name + "' does not occur in the pattern");
                names.push_back(p->name);
                it = names.end() - 1;
            }
            q->slot = (int)(it - names.begin());
        }
    }
    bool args_ok = p->kind == PKind::Call || p->kind == PKind::Add || p->kind == PKind::Mul;
    for (auto& a : q->args) a = compile(a, names, closed, args_ok);
    q->ac_fixed.clear();
    q->ac_seqs.clear();
    q->ac_absorber = -1;
    if (p->kind == PKind::Add || p->kind == PKind::Mul) {
        for (size_t i = 0; i < q->args.size(); ++i) (q->args[i]->kind == PKind::Seq ? q->ac_seqs : q->ac_fixed).push_back((int)i);
        if (q->ac_seqs.empty()) {  // the last blank (the arguments are orderless) absorbs the leftover terms
            for (size_t i = q->ac_fixed.size(); i-- > 0;)
                if (q->args[(size_t)q->ac_fixed[i]]->kind == PKind::Blank) {
                    q->ac_absorber = q->ac_fixed[i];
                    q->ac_fixed.erase(q->ac_fixed.begin() + (long)i);
                    break;
                }
        }
    }
    return q;
}

Pattern::Pattern(const PatPtr& root) {
    auto names = std::make_shared<std::vector<std::string>>();
    root_ = compile(root, *names, false, false);
    names_ = std::move(names);
}

Pattern Pattern::in_scope(const PatPtr& root, const Pattern& scope) {
    Pattern r;
    auto names = std::make_shared<std::vector<std::string>>(scope.names());
    r.root_ = compile(root, *names, true, false);
    r.names_ = scope.names_ptr();
    return r;
}

static bool call_head_ok(const Pat* p, const CallNode& c) {
    if (p->head) return c.head == p->head;
    return !c.head->is_derivative() && c.head->name == p->head_name;
}

// ---------------------------------------------------------------- matcher

namespace {

// A non-owning reference to a callable returning bool (true: keep enumerating).
class Cont {
public:
    template <class F, class = std::enable_if_t<!std::is_same_v<std::decay_t<F>, Cont>>>
    Cont(F&& f) : o_((void*)&f), fn_([](void* o) { return (*static_cast<std::remove_reference_t<F>*>(o))(); }) {}
    bool operator()() const { return fn_(o_); }

private:
    void* o_;
    bool (*fn_)(void*);
};

// Term views of the sums and products met during one rewrite (each is built once, not once per rule tried at
// the node: term_view creates the coefficient*term nodes). References stay valid (deque).
class TermViews {
public:
    const std::vector<Expr>& get(const Expr& e) {
        for (size_t i = 0; i < keys_.size(); ++i)
            if (keys_[i] == e.get()) return views_[i].second;
        keys_.push_back(e.get());
        views_.emplace_back(e, term_view(e));
        return views_.back().second;
    }

    // Called where no view is in use (between rule attempts): a large expression keeps the table short (the
    // lookup is linear).
    void trim() {
        if (keys_.size() >= kMax) {
            keys_.clear();
            views_.clear();
        }
    }

private:
    static constexpr size_t kMax = 64;
    std::vector<const Node*> keys_;
    std::deque<std::pair<Expr, std::vector<Expr>>> views_;   // the Expr keeps the key alive
};

struct Matcher {
    Bindings& b;
    TermViews* views = nullptr;

    // Every function returns false iff the visitor asked to stop.
    bool match(const Pat* p, const Expr& e, Cont k) {
        switch (p->kind) {
            case PKind::Lit: return p->lit == e ? k() : true;
            case PKind::Blank: {
                if (!satisfies(p->con, e)) return true;
                if (p->slot < 0) return k();
                Binding& s = b.slot((size_t)p->slot);
                if (s.bound) return (!s.is_seq && s.one == e) ? k() : true;
                s.bound = true;
                s.is_seq = false;
                s.one = e;
                bool r = k();
                s.bound = false;
                s.one = Expr();
                return r;
            }
            case PKind::Seq: return true;  // rejected at compile time
            case PKind::Call: {
                if (e.kind() != Kind::Call || !call_head_ok(p, as<CallNode>(e))) return true;
                return match_args(p->args, 0, as<CallNode>(e).args, 0, k);
            }
            case PKind::Pow: {
                if (e.kind() != Kind::Pow) return true;
                const auto& pw = as<PowNode>(e);
                auto k2 = [&] { return match(p->args[1].get(), pw.exp, k); };
                return match(p->args[0].get(), pw.base, k2);
            }
            case PKind::Add:
            case PKind::Mul: {
                Kind want = p->kind == PKind::Add ? Kind::Add : Kind::Mul;
                if (e.kind() != want) return true;
                if (views) return match_ac(p, views->get(e), want, e.ctx(), k);
                std::vector<Expr> terms = term_view(e);
                return match_ac(p, terms, want, e.ctx(), k);
            }
            case PKind::Cond: {
                auto k2 = [&] { return p->cond(b) ? k() : true; };
                return match(p->args[0].get(), e, k2);
            }
        }
        return true;
    }

    bool bind_seq(const Pat* p, const Expr* items, size_t n, std::optional<Kind> ac, Cont k) {
        if (!p->con.trivial())
            for (size_t i = 0; i < n; ++i)
                if (!satisfies(p->con, items[i])) return true;
        if (p->slot < 0) return k();
        Binding& s = b.slot((size_t)p->slot);
        if (s.bound) {
            if (s.is_seq) {
                if (s.items.size() != n) return true;
                for (size_t i = 0; i < n; ++i)
                    if (s.items[i] != items[i]) return true;
                return k();
            }
            return (n == 1 && s.one == items[0]) ? k() : true;
        }
        s.bound = true;
        s.is_seq = true;
        s.ac = ac;
        s.items.assign(items, items + n);
        bool r = k();
        s.bound = false;
        s.is_seq = false;
        s.ac.reset();
        s.items.clear();
        return r;
    }

    static size_t min_rest(const std::vector<PatPtr>& ps, size_t from) {
        size_t m = 0;
        for (size_t i = from; i < ps.size(); ++i)
            if (!(ps[i]->kind == PKind::Seq && ps[i]->min_len == 0)) ++m;
        return m;
    }

    bool match_args(const std::vector<PatPtr>& ps, size_t i, const std::vector<Expr>& es, size_t j, Cont k) {
        if (i == ps.size()) return j == es.size() ? k() : true;
        const Pat* p = ps[i].get();
        if (p->kind == PKind::Seq) {
            size_t rest = min_rest(ps, i + 1);
            if (es.size() < j + rest) return true;
            size_t avail = es.size() - j - rest;
            for (size_t len = (size_t)p->min_len; len <= avail; ++len) {
                auto k2 = [&] { return match_args(ps, i + 1, es, j + len, k); };
                if (!bind_seq(p, es.data() + j, len, std::nullopt, k2)) return false;
            }
            return true;
        }
        if (j >= es.size()) return true;
        auto k2 = [&] { return match_args(ps, i + 1, es, j + 1, k); };
        return match(p, es[j], k2);
    }

    // Orderless, flat matching (see the module comment).
    struct Ac {
        const Pat* p = nullptr;
        const std::vector<Expr>* terms = nullptr;
        char used_small[24];
        std::vector<char> used_big;
        char* used = used_small;
        Kind kind;
        Context* ctx;
    };

    bool match_ac(const Pat* p, const std::vector<Expr>& terms, Kind kind, Context* ctx, Cont k) {
        Ac ac;
        ac.p = p;
        size_t need = p->ac_fixed.size() + (p->ac_absorber >= 0 ? 1 : 0);
        for (int si : p->ac_seqs) need += (size_t)p->args[(size_t)si]->min_len;
        size_t n = terms.size();
        if (n < need) return true;
        if (p->ac_absorber < 0 && p->ac_seqs.empty() && n != p->ac_fixed.size()) return true;
        ac.terms = &terms;
        if (n <= sizeof ac.used_small) {
            std::fill(ac.used_small, ac.used_small + n, 0);
        } else {
            ac.used_big.assign(n, 0);
            ac.used = ac.used_big.data();
        }
        ac.kind = kind;
        ac.ctx = ctx;
        return assign(ac, 0, k);
    }

    bool assign(Ac& ac, size_t i, Cont k) {
        const auto& terms = *ac.terms;
        if (i == ac.p->ac_fixed.size()) return finish(ac, k);
        const Pat* fixed = ac.p->args[(size_t)ac.p->ac_fixed[i]].get();
        for (size_t j = 0; j < terms.size(); ++j) {
            if (ac.used[j]) continue;
            ac.used[j] = 1;
            auto k2 = [&] { return assign(ac, i + 1, k); };
            bool r = match(fixed, terms[j], k2);
            ac.used[j] = 0;
            if (!r) return false;
        }
        return true;
    }

    bool finish(Ac& ac, Cont k) {
        std::vector<Expr> rest;
        for (size_t j = 0; j < ac.terms->size(); ++j)
            if (!ac.used[j]) rest.push_back((*ac.terms)[j]);
        if (ac.p->ac_absorber >= 0) {
            if (rest.empty()) return true;
            Expr v = rest.size() == 1 ? rest[0] : (ac.kind == Kind::Add ? add(ac.ctx, rest) : mul(ac.ctx, rest));
            return match(ac.p->args[(size_t)ac.p->ac_absorber].get(), v, k);
        }
        if (ac.p->ac_seqs.empty()) return rest.empty() ? k() : true;
        std::vector<std::vector<Expr>> groups(ac.p->ac_seqs.size());
        return distribute(ac, rest, 0, groups, k);
    }

    // Every way of giving each leftover term to one of the sequence variables (terms keep canonical order).
    bool distribute(Ac& ac, const std::vector<Expr>& rest, size_t idx, std::vector<std::vector<Expr>>& groups, Cont k) {
        size_t m = ac.p->ac_seqs.size();
        if (m == 1) {
            if ((int)rest.size() < ac.p->args[(size_t)ac.p->ac_seqs[0]].get()->min_len) return true;
            return bind_seq(ac.p->args[(size_t)ac.p->ac_seqs[0]].get(), rest.data(), rest.size(), ac.kind, k);
        }
        if (idx == rest.size()) {
            for (size_t g = 0; g < m; ++g)
                if ((int)groups[g].size() < ac.p->args[(size_t)ac.p->ac_seqs[g]].get()->min_len) return true;
            return bind_groups(ac, groups, 0, k);
        }
        for (size_t g = 0; g < m; ++g) {
            groups[g].push_back(rest[idx]);
            bool r = distribute(ac, rest, idx + 1, groups, k);
            groups[g].pop_back();
            if (!r) return false;
        }
        return true;
    }

    bool bind_groups(Ac& ac, std::vector<std::vector<Expr>>& groups, size_t g, Cont k) {
        if (g == groups.size()) return k();
        auto k2 = [&] { return bind_groups(ac, groups, g + 1, k); };
        return bind_seq(ac.p->args[(size_t)ac.p->ac_seqs[g]].get(), groups[g].data(), groups[g].size(), ac.kind, k2);
    }
};

// Cheap test of the pattern's root against the subject before any bindings are allocated.
bool root_compatible(const Pat* p, const Expr& e) {
    switch (p->kind) {
        case PKind::Lit: return p->lit == e;
        case PKind::Blank: return satisfies(p->con, e);
        case PKind::Call: return e.kind() == Kind::Call && call_head_ok(p, as<CallNode>(e));
        case PKind::Add: return e.kind() == Kind::Add;
        case PKind::Mul: return e.kind() == Kind::Mul;
        case PKind::Pow: return e.kind() == Kind::Pow;
        case PKind::Cond: return root_compatible(p->args[0].get(), e);
        default: return true;
    }
}

// for_each_match with the visitor called directly (the engine's hot path: no std::function per attempt).
template <class F>
bool match_each(const Pattern& p, const Expr& e, F&& visit, TermViews* views = nullptr) {
    if (!p.root()) return true;
    if (!root_compatible(p.root().get(), e)) return true;
    Bindings b(p.names_ptr());
    Matcher m{b, views};
    auto k = [&] { return visit(static_cast<const Bindings&>(b)); };
    return m.match(p.root().get(), e, k);
}

}  // namespace

bool for_each_match(const Pattern& p, const Expr& e, const std::function<bool(const Bindings&)>& visit) {
    return match_each(p, e, visit);
}

std::optional<Bindings> first_match(const Pattern& p, const Expr& e) {
    std::optional<Bindings> out;
    for_each_match(p, e, [&](const Bindings& b) {
        out = b;
        return false;
    });
    return out;
}

std::vector<Bindings> all_matches(const Pattern& p, const Expr& e, size_t limit) {
    std::vector<Bindings> out;
    for_each_match(p, e, [&](const Bindings& b) {
        out.push_back(b);
        return limit == 0 || out.size() < limit;
    });
    return out;
}

// ---------------------------------------------------------------- instantiation

namespace {

Expr inst(const Pat* p, const Bindings& b, Context* ctx);

void inst_args(const std::vector<PatPtr>& args, const Bindings& b, Context* ctx, std::vector<Expr>& out) {
    for (auto& a : args) {
        if ((a->kind == PKind::Blank || a->kind == PKind::Seq) && a->slot >= 0) {
            const Binding& s = b.slot((size_t)a->slot);
            if (!s.bound) throw std::invalid_argument("variable '" + a->name + "' is not bound");
            if (s.is_seq) {
                out.insert(out.end(), s.items.begin(), s.items.end());
                continue;
            }
        }
        out.push_back(inst(a.get(), b, ctx));
    }
}

Expr inst(const Pat* p, const Bindings& b, Context* ctx) {
    switch (p->kind) {
        case PKind::Lit: return p->lit;
        case PKind::Blank:
        case PKind::Seq: {
            if (p->slot < 0) throw std::invalid_argument("an anonymous blank cannot appear in a right-hand side");
            const Binding& s = b.slot((size_t)p->slot);
            if (!s.bound) throw std::invalid_argument("variable '" + p->name + "' is not bound");
            return combine(s, ctx, p->name);
        }
        case PKind::Call: {
            std::vector<Expr> args;
            inst_args(p->args, b, ctx, args);
            return call(p->head ? p->head : ctx->function(p->head_name, (int)args.size()), args, ctx);
        }
        case PKind::Add:
        case PKind::Mul: {
            std::vector<Expr> args;
            inst_args(p->args, b, ctx, args);
            return p->kind == PKind::Add ? add(ctx, args) : mul(ctx, args);
        }
        case PKind::Pow: return pow(inst(p->args[0].get(), b, ctx), inst(p->args[1].get(), b, ctx));
        case PKind::Cond: return inst(p->args[0].get(), b, ctx);
    }
    return Expr();
}

}  // namespace

Expr instantiate(const Pattern& tmpl, const Bindings& b, Context* ctx) { return inst(tmpl.root().get(), b, ctx); }

// ---------------------------------------------------------------- rules

Rule make_rule(const PatPtr& lhs, const PatPtr& rhs, CondFn cond, const std::string& name) {
    Rule r;
    r.lhs = Pattern(lhs);
    r.rhs = Pattern::in_scope(rhs, r.lhs);
    r.cond = std::move(cond);
    r.name = name;
    return r;
}

Rule make_rule_fn(const PatPtr& lhs, RhsFn fn, CondFn cond, const std::string& name) {
    Rule r;
    r.lhs = Pattern(lhs);
    r.fn = std::move(fn);
    r.cond = std::move(cond);
    r.name = name;
    return r;
}

namespace {

// True when no rule can fire at a number, symbol, constant or product root: every left-hand side is rooted
// in a call, a power or a sum (looking through conditions). Products and their numeric coefficients then
// only need their factors visited, which spares building the scaled term nodes of a sum.
bool root_is_call_pow_add(const Pat* p) {
    switch (p->kind) {
        case PKind::Call:
        case PKind::Pow:
        case PKind::Add: return true;
        case PKind::Cond: return root_is_call_pow_add(p->args[0].get());
        default: return false;
    }
}

// What the root of a left-hand side can match (looking through conditions), for the dispatch of the engine: any
// node, or nodes of one kind (calls: of one head, or of any non-derivative head of one name). Only rules whose root
// can match a node are tried there; the others would fail root_compatible() before anything else (no binding, no
// callback), so skipping them changes nothing but the time.
struct RootKey {
    bool any = true;
    bool never = false;
    Kind kind = Kind::Number;
    const Head* head = nullptr;
    const std::string* name = nullptr;
};

RootKey root_key(const Pat* p) {
    RootKey k;
    switch (p->kind) {
        case PKind::Lit:
            k.any = false;
            k.kind = p->lit.kind();
            if (k.kind == Kind::Call) k.head = as<CallNode>(p->lit).head;
            return k;
        case PKind::Blank: {
            const Constraint& c = p->con;
            const bool call_only = c.head || !c.head_name.empty();
            if (!c.kind && !call_only) return k;
            k.any = false;
            k.kind = c.kind ? *c.kind : Kind::Call;
            if (call_only && k.kind != Kind::Call) k.never = true;
            if (c.head) k.head = c.head;
            else if (!c.head_name.empty()) k.name = &c.head_name;
            return k;
        }
        case PKind::Call:
            k.any = false;
            k.kind = Kind::Call;
            if (p->head) k.head = p->head;
            else k.name = &p->head_name;
            return k;
        case PKind::Add:
        case PKind::Mul:
        case PKind::Pow:
            k.any = false;
            k.kind = p->kind == PKind::Add ? Kind::Add : p->kind == PKind::Mul ? Kind::Mul : Kind::Pow;
            return k;
        case PKind::Cond: return root_key(p->args[0].get());
        case PKind::Seq: k.any = false; k.never = true; return k;
    }
    return k;
}

bool key_admits(const RootKey& k, Kind kind, const Head* head) {
    if (k.any) return true;
    if (k.never || kind != k.kind) return false;
    if (k.head) return head == k.head;
    if (k.name) return !head->is_derivative() && head->name == *k.name;
    return true;
}

// Rule indices per node kind (and per call head), in list order, built on first need.
class Dispatch {
public:
    Dispatch(const Rule* const* rules, size_t n) : rules_(rules), n_(n) {
        keys_.reserve(n);
        for (size_t i = 0; i < n; ++i) keys_.push_back(root_key(rules[i]->lhs.root().get()));
    }
    const std::vector<uint32_t>& candidates(const Expr& v) {
        const Kind kind = v.kind();
        if (kind == Kind::Call) {
            const Head* h = as<CallNode>(v).head;
            for (auto& [hh, list] : by_head_)
                if (hh == h) return list;
            by_head_.emplace_back(h, select(kind, h));
            return by_head_.back().second;
        }
        const size_t ki = (size_t)kind;
        if (ki >= kKinds) return all();
        if (!have_[ki]) {
            by_kind_[ki] = select(kind, nullptr);
            have_[ki] = true;
        }
        return by_kind_[ki];
    }

private:
    static constexpr size_t kKinds = 9;
    std::vector<uint32_t> select(Kind kind, const Head* head) const {
        std::vector<uint32_t> out;
        for (size_t i = 0; i < n_; ++i)
            if (rules_[i]->lhs.root() && key_admits(keys_[i], kind, head)) out.push_back((uint32_t)i);
        return out;
    }
    const std::vector<uint32_t>& all() {
        if (!have_all_) {
            for (size_t i = 0; i < n_; ++i) all_.push_back((uint32_t)i);
            have_all_ = true;
        }
        return all_;
    }
    const Rule* const* rules_;
    size_t n_;
    std::vector<RootKey> keys_;
    std::vector<uint32_t> by_kind_[kKinds], all_;
    bool have_[kKinds] = {}, have_all_ = false;
    std::deque<std::pair<const Head*, std::vector<uint32_t>>> by_head_;   // stable references
};

// Node -> rewritten node, open addressing on the (canonical) node pointer; the keys stay alive in the table.
class FlatMemo {
public:
    const Expr* find(const Expr& k) const {
        if (slots_.empty()) return nullptr;
        size_t h = hash(k) & mask_;
        while (slots_[h].key) {
            if (slots_[h].key.get() == k.get()) return &slots_[h].val;
            h = (h + 1) & mask_;
        }
        return nullptr;
    }
    void emplace(const Expr& k, const Expr& v) {
        if ((n_ + 1) * 2 > slots_.size()) grow();
        size_t h = hash(k) & mask_;
        while (slots_[h].key) {
            if (slots_[h].key.get() == k.get()) return;
            h = (h + 1) & mask_;
        }
        slots_[h].key = k;
        slots_[h].val = v;
        ++n_;
    }

private:
    struct Slot {
        Expr key, val;
    };
    static size_t hash(const Expr& k) { return (size_t)(k.hash() ^ (k.hash() >> 29)); }
    void grow() {
        std::vector<Slot> old = std::move(slots_);
        slots_.assign(old.empty() ? 64 : old.size() * 2, Slot());
        mask_ = slots_.size() - 1;
        for (Slot& s : old) {
            if (!s.key) continue;
            size_t h = hash(s.key) & mask_;
            while (slots_[h].key) h = (h + 1) & mask_;
            slots_[h] = std::move(s);
        }
    }
    std::vector<Slot> slots_;
    size_t mask_ = 0, n_ = 0;
};

struct Engine {
    const Rule* const* rules;
    size_t n;
    Dispatch dispatch;
    FlatMemo memo;
    TermViews views;
    size_t applications = 0;
    bool simple_roots = false;

    Engine(const Rule* const* r, size_t count) : rules(r), n(count), dispatch(r, count) {
        simple_roots = true;
        for (size_t i = 0; i < n; ++i)
            if (!root_is_call_pow_add(rules[i]->lhs.root().get())) simple_roots = false;
    }

    bool fire(const Rule& r, const Expr& v, Expr& out) {
        bool fired = false;
        match_each(r.lhs, v, [&](const Bindings& b) {
            if (r.cond && !r.cond(b)) return true;
            out = r.fn ? r.fn(b, v.ctx()) : instantiate(r.rhs, b, v.ctx());
            fired = true;
            return false;
        }, &views);
        return fired;
    }

    Expr go(const Expr& v) {
        // Atoms are cheaper to retry than to memoise (a hash node per atom); only a firing rule is remembered.
        const bool atom = v.kind() == Kind::Number || v.kind() == Kind::Symbol || v.kind() == Kind::Constant;
        if (!atom) {
            if (const Expr* hit = memo.find(v)) return *hit;
        }
        views.trim();
        Expr out;
        for (uint32_t i : dispatch.candidates(v)) {
            const Rule& r = *rules[i];
            if (fire(r, v, out)) {
                ++applications;
                memo.emplace(v, out);
                return out;
            }
        }
        if (atom) return v;
        out = descend(v);
        memo.emplace(v, out);
        return out;
    }

    Expr descend(const Expr& v) {
        Context* ctx = v.ctx();
        switch (v.kind()) {
            case Kind::Call: {
                const auto& c = as<CallNode>(v);
                std::vector<Expr> kids;
                kids.reserve(c.args.size());
                bool changed = false;
                for (const Expr& a : c.args) {
                    kids.push_back(go(a));
                    changed |= kids.back() != a;
                }
                return changed ? call(c.head, kids, ctx) : v;
            }
            case Kind::Pow: {
                const auto& p = as<PowNode>(v);
                Expr b = go(p.base), e = go(p.exp);
                return (b == p.base && e == p.exp) ? v : pow(b, e);
            }
            case Kind::Add:
                if (simple_roots) {
                    const auto& a = as<AddNode>(v);
                    std::vector<Expr> kids;
                    bool changed = false;
                    for (size_t i = 0; i < a.terms.size(); ++i) {
                        Expr r = go(a.terms[i]);
                        if (r == a.terms[i]) {
                            kids.push_back(Expr());
                            continue;
                        }
                        if (!changed) {
                            kids.reserve(a.terms.size());
                            changed = true;
                        }
                        kids.push_back(std::move(r));
                    }
                    if (!changed) return v;
                    for (size_t i = 0; i < a.terms.size(); ++i)
                        if (!kids[i]) kids[i] = a.terms[i];
                    return add_weighted(ctx, a.constant, a.coeffs, kids);
                }
                [[fallthrough]];
            case Kind::Mul: {
                const std::vector<Expr> terms = views.get(v);
                std::vector<Expr> kids;
                kids.reserve(terms.size());
                bool changed = false;
                for (const Expr& t : terms) {
                    kids.push_back(go(t));
                    changed |= kids.back() != t;
                }
                if (!changed) return v;
                return v.kind() == Kind::Add ? add(ctx, kids) : mul(ctx, kids);
            }
            default: return v;
        }
    }
};

}  // namespace

Expr rewrite(const Rule* const* rules, size_t n, const Expr& e, RewriteStats* stats) {
    Engine eng(rules, n);
    Expr r = eng.go(e);
    if (stats) {
        stats->steps += 1;
        stats->applications += eng.applications;
    }
    return r;
}

Expr rewrite_fixpoint(const Rule* const* rules, size_t n, const Expr& e, size_t max_steps, RewriteStats* stats) {
    Engine eng(rules, n);
    std::vector<Expr> history{e};
    ExprMap<size_t> seen;  // DAG nodes are canonical per context, so node identity is structural equality
    seen.emplace(e, 0);
    Expr cur = e;
    for (size_t step = 1; step <= max_steps; ++step) {
        Expr next = eng.go(cur);
        if (stats) {
            stats->steps = step;
            stats->applications = eng.applications;
        }
        if (next == cur) return cur;
        auto it = seen.find(next);
        if (it != seen.end())
            throw ReplacementLimitError("rewriteFixpoint: the rules cycle (period " +
                                        std::to_string(history.size() - it->second) + ", back at the state of step " +
                                        std::to_string(it->second) + " after " + std::to_string(step) + " steps)");
        seen.emplace(next, history.size());
        history.push_back(next);
        cur = std::move(next);
    }
    throw ReplacementLimitError("rewriteFixpoint: no fixed point within " + std::to_string(max_steps) + " steps");
}

namespace {
std::vector<const Rule*> pointers(const std::vector<Rule>& rules) {
    std::vector<const Rule*> p;
    p.reserve(rules.size());
    for (const Rule& r : rules) p.push_back(&r);
    return p;
}
}  // namespace

Expr rewrite(const Expr& e, const std::vector<Rule>& rules, RewriteStats* stats) {
    std::vector<const Rule*> p = pointers(rules);
    return rewrite(p.data(), p.size(), e, stats);
}

Expr rewrite_fixpoint(const Expr& e, const std::vector<Rule>& rules, size_t max_steps, RewriteStats* stats) {
    std::vector<const Rule*> p = pointers(rules);
    return rewrite_fixpoint(p.data(), p.size(), e, max_steps, stats);
}

}  // namespace wolfsymb::rw
