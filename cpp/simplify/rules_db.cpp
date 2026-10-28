#include "simplify/rules_db.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <stdexcept>

#include <flint/arf.h>

#include "expr/ops.hpp"
#include "poly/modular.hpp"
#include "poly/poly.hpp"
#include "simplify/kernel_api.hpp"
#include "tools/tools.hpp"

namespace wolfsymb::simp {

using rw::Binding;
using rw::Bindings;

// ---------------------------------------------------------------- oracle stack and hooks

namespace {
thread_local std::vector<Oracle*>* g_oracles = nullptr;
}

Oracle& active_oracle() {
    if (!g_oracles || g_oracles->empty()) throw std::logic_error("simplify pipeline: no assumption oracle is bound");
    return *g_oracles->back();
}

OracleScope::OracleScope(Oracle& o) {
    if (!g_oracles) g_oracles = new std::vector<Oracle*>();
    g_oracles->push_back(&o);
}

OracleScope::~OracleScope() { g_oracles->pop_back(); }

Hooks& hooks() {
    static Hooks* h = new Hooks();
    return *h;
}

void rethrow_if_fatal(const std::exception& ex) {
    if (hooks().fatal && hooks().fatal(ex)) throw;
}

// ---------------------------------------------------------------- the database

namespace {

const char* kind_name(Kind k) {
    switch (k) {
        case Kind::Number: return "number";
        case Kind::Constant: return "constant";
        case Kind::Symbol: return "symbol";
        case Kind::Call: return "call";
        case Kind::Pow: return "pow";
        case Kind::Mul: return "mul";
        case Kind::Add: return "add";
        default: return "reserved";
    }
}

int kind_from_name(const std::string& s) {
    for (int k = 0; k <= 8; ++k)
        if (s == kind_name((Kind)k)) return k;
    return -1;
}

// simprules._TYPES: a variable's type decided against the active oracle.
bool type_holds(const std::string& t, const Expr& e) {
    Context* c = e.ctx();
    if (t == "even" || t == "literalinteger") {
        auto q = real_number(e);
        if (!q || !q->is_integer()) return false;
        if (t == "literalinteger") return true;
        return !q->is_zero() && fmpz_is_even(fmpq_numref(q->re()));
    }
    Expr pred;
    if (t == "real") pred = call(c->function("element", 2), {e, symbol(c, "reals")}, c);
    else if (t == "integer") pred = call(c->function("element", 2), {e, symbol(c, "integers")}, c);
    else if (t == "positive") pred = call(c->builtin(Builtin::Lt), {c->zero(), e}, c);
    else if (t == "negative") pred = call(c->builtin(Builtin::Lt), {e, c->zero()}, c);
    else if (t == "nonnegative") pred = call(c->builtin(Builtin::Le), {c->zero(), e}, c);
    else if (t == "nonpositive") pred = call(c->builtin(Builtin::Le), {e, c->zero()}, c);
    else if (t == "nonzero") pred = call(c->builtin(Builtin::Ne), {e, c->zero()}, c);
    else throw std::invalid_argument("simplify rules: unknown variable type '" + t + "'");
    return active_oracle().holds(pred);
}

// The right sides computed by functions (simprules._FUNCTIONS).
Expr fn_rhs(const std::string& fn, const std::function<Expr(const char*)>& b) {
    if (fn == "minusOneShift") {
        // (-1)^(n + k) for an integer k: +-(-1)^n
        Expr kv = b("k"), n = b("n");
        auto q = real_number(kv);
        if (!q) throw std::invalid_argument("minusOneShift: k is not a rational number");
        fmpz_t t;
        fmpz_init(t);
        fmpz_tdiv_q(t, fmpq_numref(q->re()), fmpq_denref(q->re()));  // int(Fraction) truncates
        const bool even = fmpz_is_even(t);
        fmpz_clear(t);
        Context* c = n.ctx();
        return mul(integer(c, even ? 1 : -1), pow(integer(c, -1), n));
    }
    if (fn == "sqrtQuotient") {
        Expr p = b("p"), q = b("q");
        return div(p, pow(api_expand(mul(p, q)), p.ctx()->half()));
    }
    if (fn == "sqrtSumSquared") {
        Expr p = b("p"), q = b("q");
        Context* c = p.ctx();
        return add(add(p, q), mul(integer(c, 2), pow(api_expand(mul(p, q)), c->half())));
    }
    throw std::invalid_argument("simplify rules: unknown right-side function '" + fn + "'");
}

// What the compiled rule's callbacks share: the text (loaded fully on the first match), the variable slots.
struct RuleState {
    std::shared_ptr<RuleText> text;
    std::function<void()> load_full;
    bool expanding = false;
    std::vector<int> var_slots;  // slot of each sub_vars name in the rule's bindings
    int rest_slot = -1;
    bool has_rest = false;
    Kind op = Kind::Add;
    bool slots_ready = false;
    std::vector<std::string> slot_names;
};

void ensure_slots(RuleState& st, const Bindings& b) {
    if (st.slots_ready) return;
    const auto& names = b.names();
    auto slot = [&](const std::string& n) {
        for (size_t i = 0; i < names.size(); ++i)
            if (names[i] == n) return (int)i;
        return -1;
    };
    for (const std::string& n : st.text->sub_vars) st.var_slots.push_back(slot(n));
    if (st.has_rest) st.rest_slot = slot("restOfTerms");
    st.slots_ready = true;
}

Expr bound_one(const Bindings& b, int slot, const std::string& name) {
    if (slot < 0 || !b.slot(slot).bound) throw std::out_of_range("simplify rules: variable '" + name + "' is not bound");
    const Binding& s = b.slot(slot);
    if (s.is_seq) throw std::invalid_argument("simplify rules: variable '" + name + "' is a sequence");
    return s.one;
}

ExprMap<Expr> substitution(RuleState& st, const Bindings& b) {
    ensure_slots(st, b);
    ExprMap<Expr> sub;
    Context* c = st.text->lhs.ctx();
    for (size_t i = 0; i < st.text->sub_vars.size(); ++i) {
        const std::string& n = st.text->sub_vars[i];
        sub[symbol(c, n)] = bound_one(b, st.var_slots[i], n);
    }
    return sub;
}

Expr make_rhs(RuleState& st, const Bindings& b) {
    RuleText& t = *st.text;
    if (!t.fn.empty()) {
        ensure_slots(st, b);
        return fn_rhs(t.fn, [&](const char* name) {
            const auto& names = b.names();
            for (size_t i = 0; i < names.size(); ++i)
                if (names[i] == name) return bound_one(b, (int)i, name);
            throw std::out_of_range(std::string("simplify rules: variable '") + name + "' is not bound");
        });
    }
    st.load_full();
    return substitute(t.rhs, substitution(st, b));
}

// The last right side computed by a condition, reused by the firing that immediately follows it (rewrite engine:
// cond then fn on the same bindings).
struct Pending {
    const RuleState* st = nullptr;
    const Bindings* b = nullptr;
    Expr value;
};
thread_local Pending g_pending;

bool rule_cond(RuleState& st, const Bindings& b) {
    g_pending.st = nullptr;
    RuleText& t = *st.text;
    ExprMap<Expr> sub;
    bool have_sub = false;
    if (t.has_when) {
        st.load_full();
        sub = substitution(st, b);
        have_sub = true;
        bool any = false;
        for (const auto& alt : t.when) {
            bool all = true;
            for (const Expr& p : alt)
                if (!active_oracle().holds(substitute(p, sub))) {
                    all = false;
                    break;
                }
            if (all) {
                any = true;
                break;
            }
        }
        if (!any) return false;
    }
    if (st.expanding) return true;
    Expr made = make_rhs(st, b);
    if (!have_sub) sub = substitution(st, b);
    bool ok = leaf_count(made) <= leaf_count(substitute(t.lhs, sub)) + t.cost;
    if (ok) {
        g_pending.st = &st;
        g_pending.b = &b;
        g_pending.value = made;
    }
    return ok;
}

Expr rule_fn(RuleState& st, const Bindings& b) {
    Expr made;
    if (g_pending.st == &st && g_pending.b == &b) {
        made = std::move(g_pending.value);
        g_pending.st = nullptr;
    } else {
        made = make_rhs(st, b);
    }
    if (!st.has_rest) return made;
    ensure_slots(st, b);
    if (st.rest_slot < 0 || !b.slot(st.rest_slot).bound)
        throw std::out_of_range("simplify rules: variable 'restOfTerms' is not bound");
    const Binding& r = b.slot(st.rest_slot);
    if (r.items.empty()) return made;
    std::vector<Expr> xs;
    xs.reserve(r.items.size() + 1);
    xs.push_back(made);
    xs.insert(xs.end(), r.items.begin(), r.items.end());
    return st.op == Kind::Add ? add(made.ctx(), xs) : mul(made.ctx(), xs);
}

}  // namespace

RuleDb::RuleDb(RuleIndex ix, RuleLoader loader) : ix_(std::move(ix)), loader_(std::move(loader)) {
    triggers_ = heads_of_names(ix_.triggers);
    for (int w = 0; w < 2; ++w) {
        for (auto& [lh, rh] : ix_.heads[w]) heads_[w].emplace_back(heads_of_names(lh), heads_of_names(rh));
        compiled_[w].resize(ix_.heads[w].size());
        texts_[w].resize(ix_.heads[w].size());
    }
    compiled_[2].resize(ix_.n_moves);
    texts_[2].resize(ix_.n_moves);
    for (auto& [k, lh, rh] : ix_.sat) sat_.emplace_back(k, heads_of_names(lh), heads_of_names(rh));
    for (auto& [h, ks] : ix_.by_head) by_head_[name_id(h)] = ks;
    for (auto& [kn, ks] : ix_.by_kind) by_kind_[kind_from_name(kn)] = ks;
}

rw::Rule RuleDb::build(int which, int i) {
    auto text = std::make_shared<RuleText>();
    loader_(which, i, false, *text);
    auto st = std::make_shared<RuleState>();
    st->text = text;
    st->expanding = which != 0;
    RuleLoader loader = loader_;
    st->load_full = [loader, which, i, t = text.get()]() {
        if (!t->full) {
            loader(which, i, true, *t);
            t->full = true;
        }
    };
    std::vector<std::pair<std::string, rw::VarSpec>> vars;
    for (const std::string& n : text->vars) {
        rw::VarSpec spec;
        for (auto& [vn, ty] : text->types)
            if (vn == n) {
                std::string t = ty;
                spec.con.test = [t](const Expr& e) { return type_holds(t, e); };
            }
        vars.emplace_back(n, std::move(spec));
    }
    rw::PatPtr l = rw::pattern_from_expr(text->lhs, vars);
    const Kind lk = text->lhs.kind();
    if (lk == Kind::Add || lk == Kind::Mul) {
        st->has_rest = true;
        st->op = lk;
        if (l->kind == rw::PKind::Add || l->kind == rw::PKind::Mul) {
            std::vector<rw::PatPtr> a = l->args;
            a.push_back(rw::p_seq("restOfTerms", 0));
            l = l->kind == rw::PKind::Add ? rw::p_add(std::move(a)) : rw::p_mul(std::move(a));
        }
    }
    rw::CondFn cond = [st](const Bindings& b) { return rule_cond(*st, b); };
    rw::RhsFn fn = [st](const Bindings& b, Context*) { return rule_fn(*st, b); };
    return rw::make_rule_fn(l, fn, cond, text->name);
}

const rw::Rule* RuleDb::rule(int which, int i) {
    std::lock_guard<std::recursive_mutex> lock(mu_);
    auto& slot = compiled_[which].at(i);
    if (!slot) slot = std::make_unique<rw::Rule>(build(which, i));
    return slot.get();
}

const rw::Rule* RuleDb::table_rule(int k) {
    const int n0 = (int)ix_.heads[0].size(), n1 = (int)ix_.heads[1].size();
    if (k < n0) return rule(0, k);
    if (k < n0 + n1) return rule(1, k - n0);
    return rule(2, k - n0 - n1);
}

bool RuleDb::relevant(const Expr& e) {
    auto prof = profile(e);
    if (prof)
        return !prof->heads->disjoint(*triggers_) ||
               (prof->flags & (F_POW_BASE_POW | F_POW_BASE_NEG1 | F_HALF_OF_SUM)) != 0;
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        if (!seen.insert(x).second) continue;
        if (x.kind() == Kind::Call && triggers_->contains(call_name_id(x))) return true;
        if (x.kind() == Kind::Pow) {
            const auto& p = as<PowNode>(x);
            if (p.base.kind() == Kind::Pow || (is_number(p.base) && num_of(p.base).is_minus_one())) return true;
            if (p.base.kind() == Kind::Mul || p.base.kind() == Kind::Add) {
                auto q = real_number(p.exp);
                if (q && is_half(*q)) return true;
            }
        }
        for (const Expr& a : args(x)) stack.push_back(a);
    }
    return false;
}

const std::vector<const rw::Rule*>& RuleDb::indexed(int which, const HeadSet* hs) {
    std::lock_guard<std::recursive_mutex> lock(mu_);
    auto key = std::make_pair(which, hs);
    auto it = indexed_.find(key);
    if (it != indexed_.end()) return it->second;
    const auto& info = heads_[which];
    const HeadSet* avail = hs;
    std::vector<bool> chosen(info.size(), false);
    bool changed = true;
    while (changed) {
        changed = false;
        for (size_t i = 0; i < info.size(); ++i)
            if (!chosen[i] && info[i].first->subset_of(*avail)) {
                chosen[i] = true;
                changed = true;
                avail = union_heads(avail, info[i].second);
            }
    }
    std::vector<const rw::Rule*> out;
    for (size_t i = 0; i < info.size(); ++i)
        if (chosen[i]) out.push_back(rule(which, (int)i));
    return indexed_.emplace(key, std::move(out)).first->second;
}

const std::vector<const rw::Rule*>& RuleDb::sat_rules(const HeadSet* hs) {
    std::lock_guard<std::recursive_mutex> lock(mu_);
    auto it = sat_subsets_.find(hs);
    if (it != sat_subsets_.end()) return it->second;
    const HeadSet* avail = hs;
    std::vector<bool> chosen(sat_.size(), false);
    bool changed = true;
    while (changed) {
        changed = false;
        for (size_t j = 0; j < sat_.size(); ++j)
            if (!chosen[j] && std::get<1>(sat_[j])->subset_of(*avail)) {
                chosen[j] = true;
                changed = true;
                avail = union_heads(avail, std::get<2>(sat_[j]));
            }
    }
    std::vector<const rw::Rule*> out;
    for (size_t j = 0; j < sat_.size(); ++j)
        if (chosen[j]) out.push_back(table_rule(std::get<0>(sat_[j])));
    return sat_subsets_.emplace(hs, std::move(out)).first->second;
}

const std::vector<int>& RuleDb::site_rules(Kind kind, const HeadSet* hs) {
    std::lock_guard<std::recursive_mutex> lock(mu_);
    auto key = std::make_pair((int)kind, hs);
    auto it = sites_.find(key);
    if (it != sites_.end()) return it->second;
    std::vector<int> idx;
    auto bk = by_kind_.find((int)kind);
    if (bk != by_kind_.end()) idx.insert(idx.end(), bk->second.begin(), bk->second.end());
    for (uint32_t h : hs->ids) {
        auto bh = by_head_.find(h);
        if (bh != by_head_.end()) idx.insert(idx.end(), bh->second.begin(), bh->second.end());
    }
    std::sort(idx.begin(), idx.end());
    idx.erase(std::unique(idx.begin(), idx.end()), idx.end());
    return sites_.emplace(key, std::move(idx)).first->second;
}

namespace {
std::mutex g_db_mu;
std::shared_ptr<RuleDb>* g_db = nullptr;
}  // namespace

void set_rule_db(std::shared_ptr<RuleDb> db) {
    std::lock_guard<std::mutex> lock(g_db_mu);
    if (!g_db) g_db = new std::shared_ptr<RuleDb>();  // immortal
    *g_db = std::move(db);
}

std::shared_ptr<RuleDb> rule_db() {
    std::lock_guard<std::mutex> lock(g_db_mu);
    if (!g_db || !*g_db) throw std::logic_error("simplify pipeline: the rule database is not loaded");
    return *g_db;
}

// ---------------------------------------------------------------- apply_rules

namespace {

const HeadSet* shifted_heads() {
    static const HeadSet* s = heads_of_names({"sin", "cos", "tan", "cot", "sec", "csc"});
    return s;
}
const HeadSet* contiguous_heads() {
    static const HeadSet* s =
        heads_of_names({"besselJ", "besselY", "besselI", "besselK", "hurwitzZeta", "polygamma"});
    return s;
}

bool has_pi(const Expr& e) {  // simprules._has(e, _is_pi): every node through the argument view
    std::vector<Expr> stack{e};
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        if (is_pi(x)) return true;
        for (const Expr& a : args(x)) stack.push_back(a);
    }
    return false;
}

Expr run_rules(const Expr& e, const std::vector<const rw::Rule*>& rules) {
    try {
        return rw::rewrite_fixpoint(rules.data(), rules.size(), e, 64);
    } catch (const ReplacementLimitError&) {
        return e;   // a cycle or budget overrun: leave the expression alone
    }
}

Expr contiguous(const Expr& e) {
    if (has_heads(e, contiguous_heads())) {
        if (!hooks().contiguous) throw std::logic_error("simplify pipeline: no contiguous hook");
        return hooks().contiguous(e);
    }
    return e;
}

}  // namespace

Expr apply_rules(const Expr& e0, Oracle& oracle) {
    std::shared_ptr<RuleDb> db = rule_db();
    Expr e = e0;
    if (!db->relevant(e)) return contiguous(e);
    {
        OracleScope bound(oracle);
        auto prof = profile(e);
        if ((prof ? (prof->flags & F_PI) != 0 : has_pi(e)) && has_heads(e, shifted_heads())) {
            if (!hooks().shift_reduce) throw std::logic_error("simplify pipeline: no shift_reduce hook");
            e = hooks().shift_reduce(e, oracle);
        }
        e = run_rules(e, db->indexed(0, heads_of(e)));
        const HeadSet* hs = heads_of(e);
        static const uint32_t atan_id = name_id("atan");
        if (hs->contains(atan_id)) {
            e = atan_linear(e);
            hs = heads_of(e);
        }
        Expr cand = run_rules(e, db->indexed(1, hs));
        if (cand != e) {
            cand = run_rules(cand, db->indexed(0, heads_of(cand)));
            const long lc = leaf_count(e);
            const long lcc = leaf_count(cand);
            if (lcc >= lc && lcc <= 4 * lc) {
                try {  // the expansion may cancel only after the terms are put over a common denominator
                    cand = api_together(cand);
                } catch (const std::exception& ex) {
                    rethrow_if_fatal(ex);
                }
            }
            if (leaf_count(cand) < lc) e = cand;
        }
    }
    return contiguous(e);
}

// ---------------------------------------------------------------- arctangent sums (Machin)

namespace {

double to_double(const Num& q) {  // float(Fraction): correctly rounded
    arf_t n, d, r;
    arf_init(n);
    arf_init(d);
    arf_init(r);
    arf_set_fmpz(n, fmpq_numref(q.re()));
    arf_set_fmpz(d, fmpq_denref(q.re()));
    arf_div(r, n, d, 53, ARF_RND_NEAR);
    double v = arf_get_d(r, ARF_RND_NEAR);
    arf_clear(n);
    arf_clear(d);
    arf_clear(r);
    return v;
}

struct AtanTerm {
    long c;
    Num q;
};

std::optional<AtanTerm> atan_term(const Expr& t0) {
    static const uint32_t atan_id = name_id("atan");
    Expr t = t0;
    Num c(1);
    if (t.kind() == Kind::Mul) {
        std::vector<Expr> rest, atans;
        for (const Expr& a : args(t)) (call_name_id(a) == atan_id ? atans : rest).push_back(a);
        if (atans.size() != 1 || rest.size() != 1) return std::nullopt;
        auto r = real_number(rest[0]);
        if (!r) return std::nullopt;
        c = *r;
        t = atans[0];
    }
    if (call_name_id(t) != atan_id || !c.is_integer()) return std::nullopt;
    auto q = real_number(args(t)[0]);
    if (!q) return std::nullopt;
    if (!c.fits_si()) return std::nullopt;  // the reference loops |c| times; such a coefficient never folds
    return AtanTerm{c.get_si(), *q};
}

long py_mod(long a, long m) {
    long r = a % m;
    return r < 0 ? r + m : r;
}

std::optional<long> axis_multiple(const std::vector<const AtanTerm*>& terms) {
    Num a(1), b(0);
    double val = 0.0;
    for (const AtanTerm* t : terms) {
        const long c = t->c;
        for (long s = 0; s < std::labs(c); ++s) {
            Num u(1), v = c > 0 ? t->q : -t->q;
            Num na = a * u - b * v, nb = a * v + b * u;
            a = std::move(na);
            b = std::move(nb);
        }
        val += (double)c * std::atan(to_double(t->q));
    }
    const double pi = 3.141592653589793;
    const double kd = std::nearbyint(val / (pi / 4));
    const long k = (long)kd;
    if (std::fabs(val - (double)k * pi / 4) > 1e-9) return std::nullopt;
    Num ca(1), cb(0);
    for (long s = 0; s < py_mod(k, 8); ++s) {
        Num na = ca - cb, nb = ca + cb;
        ca = std::move(na);
        cb = std::move(nb);
    }
    Num re = a * ca + b * cb, im = b * ca - a * cb;
    if (im.is_zero() && re.is_positive_real()) return k;
    return std::nullopt;
}

std::optional<Expr> fold_atans(const std::vector<Expr>& as_) {
    std::vector<std::pair<size_t, AtanTerm>> idx;
    for (size_t i = 0; i < as_.size(); ++i)
        if (auto t = atan_term(as_[i])) idx.emplace_back(i, *t);
    if (idx.size() < 2) return std::nullopt;
    const size_t n = idx.size();
    for (size_t size = n; size >= 2; --size) {
        if (size > 5) continue;
        // combinations(idx, size) in lexicographic order
        std::vector<size_t> pick(size);
        for (size_t j = 0; j < size; ++j) pick[j] = j;
        while (true) {
            long total = 0;
            for (size_t j : pick) total += std::labs(idx[j].second.c);
            if (total <= 12) {
                std::vector<const AtanTerm*> ts;
                for (size_t j : pick) ts.push_back(&idx[j].second);
                if (auto k = axis_multiple(ts)) {
                    std::vector<bool> drop(as_.size(), false);
                    for (size_t j : pick) drop[idx[j].first] = true;
                    std::vector<Expr> rest;
                    for (size_t i = 0; i < as_.size(); ++i)
                        if (!drop[i]) rest.push_back(as_[i]);
                    Context* c = as_[0].ctx();
                    rest.push_back(div(mul(integer(c, *k), constant(c, ConstantId::Pi)), integer(c, 4)));
                    return add(c, rest);
                }
            }
            // next combination
            size_t j = size;
            while (j > 0 && pick[j - 1] == n - size + (j - 1)) --j;
            if (j == 0) break;
            ++pick[j - 1];
            for (size_t m = j; m < size; ++m) pick[m] = pick[m - 1] + 1;
        }
    }
    return std::nullopt;
}

Expr atan_linear_rec(const Expr& e0, ExprMap<Expr>& memo) {
    auto it = memo.find(e0);
    if (it != memo.end()) return it->second;
    Expr e = e0;
    const Kind k = e.kind();
    if ((k == Kind::Add || k == Kind::Mul || k == Kind::Pow || k == Kind::Call) && !args(e).empty()) {
        std::vector<Expr> nw;
        for (const Expr& a : args(e)) nw.push_back(atan_linear_rec(a, memo));
        e = from_args(e, nw);   // the reference always rebuilds (a fresh argument list is never identical)
    }
    if (e.kind() == Kind::Add) {
        std::vector<Expr> as_ = args(e);
        if (auto got = fold_atans(as_)) {
            memo.emplace(e0, *got);
            return *got;
        }
    }
    memo.emplace(e0, e);
    return e;
}

}  // namespace

Expr atan_linear(const Expr& e) {
    ExprMap<Expr> memo;
    return atan_linear_rec(e, memo);
}

// ---------------------------------------------------------------- rule moves

namespace {

const HeadSet* node_heads(const Expr& e, ExprMap<const HeadSet*>& memo) {
    auto it = memo.find(e);
    if (it != memo.end()) return it->second;
    const HeadSet* s = e.kind() == Kind::Call ? intern_heads({call_name_id(e)}) : empty_heads();
    for (const Expr& a : args(e)) s = union_heads(s, node_heads(a, memo));
    memo.emplace(e, s);
    return s;
}

struct Site {
    std::vector<int> path;
    Expr node;
    const std::vector<int>* idx;
};

std::vector<std::pair<std::vector<int>, Expr>> paths(const Expr& e, size_t cap = 48) {
    std::vector<std::pair<std::vector<int>, Expr>> out;
    ExprSet seen;
    std::deque<std::pair<std::vector<int>, Expr>> queue;
    queue.emplace_back(std::vector<int>{}, e);
    while (!queue.empty() && out.size() < cap) {
        auto [p, x] = std::move(queue.front());
        queue.pop_front();
        if (!seen.insert(x).second) continue;
        out.emplace_back(p, x);
        const Kind k = x.kind();
        const bool inner = k == Kind::Add || k == Kind::Mul || k == Kind::Pow || k == Kind::Call;
        const std::vector<Expr>& xs = args(x);
        for (size_t i = 0; i < xs.size(); ++i) {
            const Kind ka = xs[i].kind();
            if (inner && ka != Kind::Number && ka != Kind::Symbol && ka != Kind::Constant) {
                std::vector<int> q = p;
                q.push_back((int)i);
                queue.emplace_back(std::move(q), xs[i]);
            }
        }
    }
    return out;
}

// _live_rules: the candidates that fire somewhere in e; value = the single-rule root run (empty: it raised).
void live_split(const Expr& e, RuleDb& db, const std::vector<int>& group, std::map<int, Expr>& live) {
    std::vector<const rw::Rule*> rs;
    for (int i : group) rs.push_back(db.table_rule(i));
    rw::RewriteStats st;
    Expr out;
    try {
        out = rw::rewrite(rs.data(), rs.size(), e, &st);
    } catch (const std::exception& ex) {
        rethrow_if_fatal(ex);
        if (group.size() == 1) {
            live[group[0]] = Expr();
            return;
        }
        st.applications = 1;
    }
    if (st.applications == 0) return;
    if (group.size() == 1) {
        live[group[0]] = out;
        return;
    }
    const size_t h = group.size() / 2;
    live_split(e, db, std::vector<int>(group.begin(), group.begin() + h), live);
    live_split(e, db, std::vector<int>(group.begin() + h, group.end()), live);
}

}  // namespace

std::vector<std::pair<std::string, Expr>> rule_moves(const Expr& e, Oracle& oracle, long max_moves) {
    std::shared_ptr<RuleDb> db = rule_db();
    std::vector<std::pair<std::string, Expr>> out;
    ExprSet seen{e};
    std::vector<Site> sites;
    std::vector<int> every;
    ExprMap<const HeadSet*> memo;
    for (auto& [p, node] : paths(e)) {
        const HeadSet* hs = heads(node);
        if (!hs) hs = node_heads(node, memo);
        const std::vector<int>& idx = db->site_rules(node.kind(), hs);
        sites.push_back({p, node, &idx});
        every.insert(every.end(), idx.begin(), idx.end());
    }
    std::sort(every.begin(), every.end());
    every.erase(std::unique(every.begin(), every.end()), every.end());
    OracleScope bound(oracle);
    const std::vector<const rw::Rule*>& sat_rules = db->sat_rules(heads_of(e));
    {
        // _no_moves: one run of the saturation rules and all candidates
        std::vector<const rw::Rule*> raw = sat_rules;
        for (int i : every) raw.push_back(db->table_rule(i));
        bool none = false;
        try {
            rw::RewriteStats st;
            rw::rewrite(raw.data(), raw.size(), e, &st);
            none = st.applications == 0;
        } catch (const std::exception& ex) {
            rethrow_if_fatal(ex);
            none = false;
        }
        if (none) return out;
    }
    // a saturation round: all expanding rules at all their sites at once (egg applies every match per iteration)
    Expr sat;
    try {
        sat = rw::rewrite_fixpoint(sat_rules.data(), sat_rules.size(), e, 8);
    } catch (const std::exception& ex) {
        rethrow_if_fatal(ex);
        sat = e;
    }
    if (sat != e) {
        seen.insert(sat);
        out.emplace_back("saturate", sat);
    }
    std::map<int, Expr> live;
    if (!every.empty()) live_split(e, *db, every, live);
    for (const Site& s : sites) {
        for (int i : *s.idx) {
            auto lv = live.find(i);
            if (lv == live.end()) continue;
            Expr nw;
            if (s.path.empty()) {
                nw = lv->second;
                if (!nw) continue;
            } else {
                const rw::Rule* r = db->table_rule(i);
                try {
                    nw = rw::rewrite(&r, 1, s.node);
                } catch (const std::exception& ex) {
                    rethrow_if_fatal(ex);
                    continue;
                }
            }
            if (nw == s.node) continue;
            Expr cand = s.path.empty() ? nw : replace_at(e, s.path, nw);
            if (seen.insert(cand).second) {
                out.emplace_back(db->table_name(i), cand);
                if ((long)out.size() >= max_moves) return out;
            }
        }
    }
    return out;
}

}  // namespace wolfsymb::simp
